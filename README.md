# Image cipher code

Code for the paper

> Harendra Singh, *What the Usual Security Metrics of Image Encryption Cannot Show: A Controlled Test With a Chaotic Reference Cipher* (manuscript, not yet peer reviewed).

The paper tests how much the usual metrics of image encryption (NPCR, UACI, entropy, correlation, chi-square) say about security. It compares uniform random images, two ciphers with a security reduction and three deliberately weak ciphers that are broken on every test image.

**Research code. Do not use it to protect real data.** It is not constant-time and has not been reviewed independently. For production use take a vetted authenticated cipher such as AES-GCM-SIV.

## Quick start

**In the browser, nothing to install:** open `image_cipher_reproduce.ipynb` in [Google Colab](https://colab.research.google.com/) and choose *Runtime, Run all*. The notebook holds all the code it needs, takes about half an hour and ends with a table that compares each result with the paper.

**MATLAB (R2016b or later, no toolbox) or GNU Octave:**

```matlab
cd HybridImageCipher
runTests          % 20 tests, ends with "All 20 tests passed."
main_demo         % encrypts and decrypts one image and plots the result
```

**C and Python on Linux** (GCC, OpenSSL 3, Python 3):

```bash
pip install -r requirements.txt
python3 cipher_from_paper.py      # cipher against the reference vectors: prints True four times
python3 attacks_from_paper.py     # breaks the three weak ciphers without the key, 1 to 2 minutes
gcc -O3 -march=native -ffp-contract=off -shared -fPIC -o libhic.so hic.c -lcrypto
python3 benchmark.py              # compiled cipher and running times
```

## Contents

| File | Purpose | In the paper |
|---|---|---|
| `HybridImageCipher/` | The cipher in MATLAB, with its own README | Section III |
| `HybridImageCipher/experiments/` | Tests on 100 images, weak ciphers and attacks | Sections V and VI |
| `image_cipher_reproduce.ipynb` | Repeats the C, Python and Octave results | Appendices, Sections III, VI |
| `hic.c`, `benchmark.py`, `scaling.py` | Compiled cipher, reference vectors, damage bound, running times | Table IV, Fig. 4, Section VI-G |
| `cipher_from_paper.py` | The cipher written from the text of the paper alone | Appendix A |
| `attacks_from_paper.py` | The three weak ciphers and the attacks on them in Python; recovers the reference image without the key | Section V-D, Appendix B |
| `local_entropy_exact.py` | Exact mean and deviation of the local entropy; with the argument `table`, all intervals of Table 4 in Wu et al. (2013) with division by k and by sqrt(k) | Section VI-D |
| `local_entropy_sim.c` | Share of random images that each interval for local entropy accepts | Section VI-D |
| `test_dependence.py`, `test_dependence.c` | Dependence of the seven tests on simulated random images | Section VI-B |
| `lattice_integer_check.c` | Exactness of the lattice in double precision | Lemma 1 |
| `commitment_check.py` | Encoding of the tag input and the five cases of the commitment proof, on a scaled-down copy | Lemma 2, Proposition 1 |
| `lattice_testu01.c` | Output of the lattice as a generator for TestU01 | Section VI-E |
| `keybits.m` | Key bits of the weak cipher *Linked-256* that have no effect | Section VI-B |

The header of each file says how to compile and run it.

## Repeating the tests on 100 images

1. Download the volumes *aerials*, *misc* and *textures* of the [USC-SIPI image database](https://sipi.usc.edu/database/) and unpack them into a folder `sipi` in MATLAB's temporary folder (`tempdir`).
2. In `HybridImageCipher/experiments` run `paperExperiments('dataset')`, `paperExperiments('stats')`, `paperReplicate`, `paperControls('replicate')`, `paperControls('edge')` and `paperControls('attack')`.
3. The results are written to `HybridImageCipher/paper_results`. **Existing files there are overwritten.**

The USC-SIPI images are not included, because most of them are under the copyright of others. The five images in `HybridImageCipher/images` come from the scikit-image collection: `camera` (by Lav Varshney), `brick`, `grass` and `gravel` are CC0, and `tissue_rgb` has no known copyright restrictions.

## Copyright

Copyright (c) 2026 Harendra Singh. All rights reserved. The code is provided for viewing and for checking the results of the paper; for that purpose it may be downloaded and run without changes. Any other use needs written permission, see `LICENSE`. The sample images in `HybridImageCipher/images` keep the terms stated above.

## Contact

Harendra Singh, Banda University of Agriculture and Technology, Uttar Pradesh, India, harendra.csit@gmail.com
