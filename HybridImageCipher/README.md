# Hybrid image cipher (MATLAB)

Authenticated encryption of grey-level or RGB images (8 bits per sample): a chaotic
permutation-diffusion layer beneath a ChaCha20 mask, keyed through a synthetic IV.
Plain MATLAB, R2016b or later, no toolboxes.

## Start

1. `runTests` checks the installation against published test vectors and a fixed
   reference cipher-image. Do this first.
2. `main_demo` encrypts an image, stores it, reloads it, decrypts it and plots the
   result. Set `imageFile` to your own image.
3. `addpath analysis; runSecurityAnalysis` reproduces the measured values. It encrypts
   several hundred images; `runSecurityAnalysis(20)` is a shorter run.

## Use in your own code

```matlab
key = secureRandomBytes(32);            % secret; needs the core folder on the path
[C, meta] = encryptImage(P, key);       % P: uint8, M x N or M x N x 3
P2 = decryptImage(C, meta, key);        % raises an error if anything was altered
```

Store `C` losslessly (PNG or TIFF, never JPEG) together with `meta`, which holds the
public nonce and tag. Only `key` is secret. A password is not a key.

## Files

| File | Purpose |
|---|---|
| `encryptImage.m`, `decryptImage.m` | The cipher |
| `core/masterSubkeys.m`, `core/imageTag.m` | Key separation; tag and synthetic IV |
| `core/imageSchedule.m` | Per-image permutation, diffusion keystreams, mask |
| `core/chaoticLattice.m` | Counter-driven integer skew-tent lattice |
| `core/diffuseForward.m`, `core/diffuseInverse.m`, `core/aesSbox.m` | Chained diffusion |
| `core/sha256.m`, `core/hmacSha256.m`, `core/chacha20Keystream.m` | Standard primitives |
| `core/secureRandomBytes.m` | Random bytes from the operating system |
| `analysis/` | Metrics, ablation, textbook-cipher attack, image preparation |
| `experiments/` | The experiments of the paper on 100 images; see the header of each script |
| `results/` | Output of `runSecurityAnalysis` on the five images in `images/` and two constant ones |

## Status

- All 20 tests pass in MATLAB R2026b (MATLAB Online) and in GNU Octave 8.4 on Linux. The
  Windows branch of `secureRandomBytes.m` is untested; `runTests` settles this on your machine.
- A C implementation and a Python implementation written from the text of the paper produce
  the same tags and cipher-images for the reference images.
- Research code. The chaotic layer has not been reviewed by others, and look-ups and
  sorting do not run in constant time. For production use, take a vetted AES-GCM or
  ChaCha20-Poly1305 library.

## Test images

`camera` (by Lav Varshney), `brick`, `grass` and `gravel` are CC0. `tissue_rgb` has no known
copyright restrictions. All come from the scikit-image collection.
