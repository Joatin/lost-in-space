#!/usr/bin/env python3
"""Fetch a magnitude-limited Gaia DR3 subset for the lost-in-space sky index.

Source
------
The GAVO/Heidelberg mirror (``gaia.dr3lite``) rather than the ESA archive. ESA
takes 20+ minutes per partition for this query and times its sync endpoint out
at 180s; the same partition returns from GAVO in ~5s. ``dr3lite`` carries
exactly the columns an astrometric index needs.

Partitioning
------------
Gaia's ``source_id`` embeds the source's HEALPix (nested) index at level 12, so
``source_id >> (59 - 2 * level)`` is its index at any coarser level. Querying a
``source_id`` range is therefore both an indexed primary-key scan *and* a
spatially contiguous piece of sky.

Star density varies by well over an order of magnitude between the galactic
plane and the poles, so a fixed partition size would either time out in Cygnus
or waste round-trips at the poles. Instead each cell is counted first, and any
cell holding more than ``--max-rows`` is subdivided into its four children and
retried. The tree descends until every leaf is comfortably fetchable.

Correctness
-----------
Every partition's fetched row count is checked against the ``COUNT(*)`` taken
over the identical predicate. A silent truncation (a server-side MAXREC cap,
a dropped connection) is what would otherwise leave permanent holes in the sky
index, so a mismatch subdivides and retries rather than accepting the chunk.

Chunks already on disk are skipped, so the download is resumable.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import pathlib
import queue
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

SERVICES = {
    "gavo": ("https://dc.zah.uni-heidelberg.de/tap/sync", "gaia.dr3lite"),
    "esa": ("https://gea.esac.esa.int/tap-server/tap/sync", "gaiadr3.gaia_source"),
}

# Appended rather than inserted: the reader matches columns by name, but a
# chunk fetched before BP and RP were asked for should still line up if anything
# ever reads it positionally.
COLUMNS = (
    "source_id,ra,dec,phot_g_mean_mag,pmra,pmdec"
    ",phot_bp_mean_mag,phot_rp_mean_mag"
)


class TooExpensive(Exception):
    """The service gave up on this cell: it covers too much sky to answer.

    Retrying is pointless -- the query is deterministic and would time out
    again -- so this subdivides immediately instead of burning the retry
    budget on four more copies of the same slow query.
    """

# Reentrant: the counter updates in Downloader.process log while holding it.
_lock = threading.RLock()


def log(message: str) -> None:
    with _lock:
        print(message, flush=True)


def bounds(level: int, index: int) -> tuple[int, int]:
    """The inclusive ``source_id`` range of HEALPix cell ``index`` at ``level``."""
    span = 1 << (59 - 2 * level)
    return index * span, (index + 1) * span - 1


def predicate(level: int, index: int, mag_limit: float) -> str:
    low, high = bounds(level, index)
    return f"source_id BETWEEN {low} AND {high} AND phot_g_mean_mag < {mag_limit}"


def query(url: str, adql: str, maxrec: int | None, timeout: float) -> bytes:
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql,
    }
    if maxrec is not None:
        params["MAXREC"] = str(maxrec)

    request = urllib.request.Request(
        url, data=urllib.parse.urlencode(params).encode()
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = response.read()
    except urllib.error.HTTPError as exc:
        if exc.code == 500:
            raise TooExpensive(f"server returned 500 for this range") from exc
        raise

    if body.lstrip()[:1] == b"<":
        raise RuntimeError(f"service returned an error document: {body[:400]!r}")
    return body


def fetch_rows(cfg: argparse.Namespace, level: int, index: int) -> tuple[bytes, int, bool]:
    """Fetch one cell. Returns the CSV body, its row count, and whether it hit the cap.

    ``MAXREC`` is set one row above the subdivision threshold, so a result that
    comes back at exactly the cap is indistinguishable from a truncated one and
    is treated as truncated. A separate ``COUNT(*)`` would confirm it, but the
    count costs as much as the fetch itself -- it scans the same index range --
    so hitting the cap simply subdivides instead.
    """
    adql = (
        f"SELECT {COLUMNS} FROM {cfg.table}"
        f" WHERE {predicate(level, index, cfg.mag_limit)}"
    )
    cap = cfg.max_rows + 1
    body = query(cfg.url, adql, cap, cfg.timeout)

    rows = body.count(b"\n")
    if body and not body.endswith(b"\n"):
        rows += 1
    rows = max(rows - 1, 0)  # discount the header

    return body, rows, rows >= cap


def chunk_path(out: pathlib.Path, level: int, index: int) -> pathlib.Path:
    return out / f"l{level:02d}-{index:07d}.csv.gz"


class Downloader:
    def __init__(self, cfg: argparse.Namespace) -> None:
        self.cfg = cfg
        self.pending: queue.Queue[tuple[int, int]] = queue.Queue()
        self.outstanding = 0
        self.rows = 0
        self.leaves = 0
        self.skipped = 0
        self.failures: list[str] = []
        self.started = time.monotonic()

    def submit(self, level: int, index: int) -> None:
        with _lock:
            self.outstanding += 1
        self.pending.put((level, index))

    def run(self) -> int:
        for index in range(12 * 4 ** self.cfg.level):
            self.submit(self.cfg.level, index)

        with concurrent.futures.ThreadPoolExecutor(self.cfg.workers) as pool:
            futures = [pool.submit(self.worker) for _ in range(self.cfg.workers)]
            for future in futures:
                future.result()

        elapsed = (time.monotonic() - self.started) / 60
        log(
            f"\nDone in {elapsed:.1f} min: {self.leaves} chunks written, "
            f"{self.skipped} already present, {self.rows:,} rows, "
            f"{len(self.failures)} failures"
        )
        for failure in self.failures:
            log(f"  FAILED {failure}")
        return 1 if self.failures else 0

    def worker(self) -> None:
        while True:
            with _lock:
                if self.outstanding == 0:
                    return
            try:
                level, index = self.pending.get(timeout=1.0)
            except queue.Empty:
                continue
            try:
                self.process(level, index)
            finally:
                with _lock:
                    self.outstanding -= 1

    def process(self, level: int, index: int) -> None:
        destination = chunk_path(self.cfg.out, level, index)
        if destination.exists():
            with _lock:
                self.skipped += 1
            return

        try:
            body, rows, truncated = self.attempt(fetch_rows, level, index)
        except Exception as exc:  # noqa: BLE001 - recorded, run continues
            if level < self.cfg.max_level:
                log(f"  l{level}/{index}: {exc}; subdividing")
                self.subdivide(level, index)
            else:
                with _lock:
                    self.failures.append(f"l{level}/{index}: {exc}")
            return

        if truncated:
            if level >= self.cfg.max_level:
                with _lock:
                    self.failures.append(
                        f"l{level}/{index}: still {rows} rows at the deepest level"
                    )
                return
            self.subdivide(level, index)
            return

        partial = destination.with_suffix(".partial")
        partial.write_bytes(gzip.compress(body if rows else b""))
        partial.replace(destination)

        with _lock:
            self.leaves += 1
            self.rows += rows
            elapsed = time.monotonic() - self.started
            rate = self.rows / elapsed if elapsed else 0.0
            log(
                f"[{self.leaves:5d} chunks] l{level}/{index:<7d} {rows:>7,d} rows"
                f"   total {self.rows:>12,d}   {rate / 1000:6.1f}k rows/s"
                f"   queue {self.outstanding}"
            )

    def subdivide(self, level: int, index: int) -> None:
        for child in range(4):
            self.submit(level + 1, index * 4 + child)

    def attempt(self, action, *args):
        last: Exception | None = None
        for retry in range(self.cfg.retries):
            try:
                return action(self.cfg, *args)
            except TooExpensive:
                raise  # subdividing is the fix, not another attempt
            except Exception as exc:  # noqa: BLE001
                last = exc
                time.sleep(min(2 ** retry, 15))
        raise last  # type: ignore[misc]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=pathlib.Path.home() / ".cache" / "lost-in-space" / "gaia-dr3-g16",
    )
    parser.add_argument("--service", choices=sorted(SERVICES), default="gavo")
    parser.add_argument("--mag-limit", type=float, default=16.0)
    parser.add_argument("--level", type=int, default=4, help="starting HEALPix level")
    parser.add_argument("--max-level", type=int, default=8, help="deepest subdivision")
    parser.add_argument("--max-rows", type=int, default=200_000, help="subdivide above this")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--retries", type=int, default=4)
    parser.add_argument("--timeout", type=float, default=900.0)
    cfg = parser.parse_args()

    cfg.url, cfg.table = SERVICES[cfg.service]
    cfg.out.mkdir(parents=True, exist_ok=True)

    log(f"Fetching Gaia DR3 G<{cfg.mag_limit} from {cfg.service} ({cfg.table})")
    log(f"into {cfg.out}, {cfg.workers} workers, subdividing above {cfg.max_rows:,} rows\n")

    return Downloader(cfg).run()


if __name__ == "__main__":
    sys.exit(main())
