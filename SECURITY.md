# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `0.1.x` | Yes |

## Memory & FITS Parsing Safety Model

`daksha-sentinel` is implemented in memory-safe pure Rust with zero external C/C++/Fortran libraries (`cfitsio`, `heasoft`, `glog`, `pil`, OpenSSL) and enforces:

- **Constant-Memory Streaming**: Large archival CZTI event tables (`Q0–Q3`) are processed via `1 MB` rolling buffers and `O(log N)` binary-search epoch seeking rather than loading multi-gigabyte tables into RAM.
- **Bounds & Schema Validation**: FITS HDU row widths (`NAXIS1`), coded-mask dimensions (`64 × 64`), detector pixel coordinates (`detx < 64`, `dety < 64`), quadrant indices (`0..4`), and `TZERO = 32768` unsigned conversions are explicitly checked prior to indexing.
- **Safe Coded-Aperture Reconstruction**: Eliminates the out-of-bounds memory corruption / segmentation faults observed in legacy C++ `cztimage` on observations such as `GX 339–4` (`ObsID 9000004222`).

## Reporting a Vulnerability

Please report security vulnerabilities privately via [GitHub Security Advisories](https://github.com/meural-operator/daksha-sentinel/security/advisories/new) rather than opening a public issue. Include reproduction steps, affected version, and minimal sample inputs where possible.
