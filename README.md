[![Cargo Build & Test](https://github.com/Joatin/lost-in-space/actions/workflows/ci.yaml/badge.svg)](https://github.com/Joatin/lost-in-space/actions/workflows/ci.yaml)

# Lost in Space

A high-performance plate solving library in Rust. **Lost in Space** supports both **relative image solving** (matching 
images against each other) and **global blind plate solving**. It is designed for speed and flexibility, leveraging 
Rust's ecosystem for parallel and efficient image processing.

## Features

- Relative image plate solving (match images to each other)
- Global blind plate solving
- Optional FITS file support (`fits` feature)
- Parallel processing using [`rayon`](https://crates.io/crates/rayon)
- Image handling with [`image`](https://crates.io/crates/image)
- Pure Rust, fast, and safe

## Installation

Add this to your `Cargo.toml`:

```toml
[dependencies]
lost-in-space = "0.1" # replace with the latest version
```
To enable FITS file support:
```toml
[dependencies]
lost-in-space = { version = "0.1", features = ["fits"] }
```

## Performance

The library uses rayon for multi-threaded computation and image for efficient image processing. This makes it suitable 
for large datasets or high-resolution astronomical images.

## Contributing

Contributions are welcome! Please open issues or pull requests on GitHub.

#### License

<sup>
Licensed under either of <a href="LICENSE-APACHE">Apache License, Version
2.0</a> or <a href="LICENSE-MIT">MIT license</a> at your option.
</sup>

<br>

<sub>
Unless you explicitly state otherwise, any contribution intentionally submitted
for inclusion in this crate by you, as defined in the Apache-2.0 license, shall
be dual licensed as above, without any additional terms or conditions.
</sub>