# Philip Carder: offline construction archive

This directory mirrors Philip Carder's Zenodo files for work on kissing-number
lower bounds with no Zenodo access at runtime. The files are third-party
reference constructions, not results newly obtained in this repository.

| Dimension | Points in the kissing witness | Archive |
| --- | ---: | --- |
| 33 | 370,588 | [December 1](zenodo-24707886/kissing-33-370588-submission.zip) |
| 34 | 391,008 | [November 28 collection](zenodo-24619144/kissing-records-2026-11-28.zip) |
| 35 | 415,368 | [December 1](zenodo-24707886/kissing-35-415368-submission.zip) |
| 38 | 652,088 | [November 28 collection](zenodo-24619144/kissing-records-2026-11-28.zip), historical |
| 40 | 1,139,175 | [November 28 collection](zenodo-24619144/kissing-records-2026-11-28.zip) |

The November 28 archive also contains the earlier 33D (370,576) and 35D
(415,364) constructions. The December 1 files include directly readable
[33D](zenodo-24707886/kissing-33-370588-certificate.txt) and
[35D](zenodo-24707886/kissing-35-415368-certificate.txt) certificates.

The later [38D 3,106-octad input](zenodo-24708014/A38_8_8_3106.txt) and the other
14 constant-weight codes are in a separate record. The octad file contains
zero-based coordinate supports, not a complete kissing witness; it is the
input for later 38D constructions, including this project's
[662,540-point witness](../../verifications/improved/dim38-carder-octads-star-root-662540/).
The older 652,088-point construction should not be used as the current
38D comparison target.

## Work offline

From this directory, unpack one dimension's upstream README, verifier, witness
and predecessor license. The output directory must be new.

```sh
python3 unpack.py 34 /tmp/carder-34
python3 unpack.py 33 /tmp/carder-33
python3 unpack.py 33 /tmp/carder-33-old --points 370576
cd /tmp/carder-34
python3 verify.py
```

The upstream verifiers require Python 3.10+ and NumPy (the archives recommend
NumPy 2.0+). None of the unpacking commands use the network. For the octad file,
run `python3 zenodo-24708014/check_code.py zenodo-24708014/A38_8_8_3106.txt 38 8 8`.
Raw source files are unmodified; their Zenodo MD5 values and local SHA-256
values are in [MANIFEST.tsv](MANIFEST.tsv). The manifest describes archive
integrity, not a fresh verification of every published mathematical claim.

## Attribution and licenses

- Philip Carder, *Improved kissing configurations in dimensions 33, 34, 35,
  38 and 40* (2026-11-28), [version DOI 10.5281/zenodo.24619144](https://doi.org/10.5281/zenodo.24619144).
  Zenodo license: [MIT](LICENSE-MIT.txt).
- Philip Carder, *Improved kissing configurations in dimensions 33 and 35*
  (2026-12-01), [version DOI 10.5281/zenodo.24707886](https://doi.org/10.5281/zenodo.24707886).
  Zenodo license: [MIT](LICENSE-MIT.txt).
- Philip Carder, *Improved lower bounds for constant-weight codes A(n,d,w),
  d = 6 and 8* (2026), [version DOI 10.5281/zenodo.24708014](https://doi.org/10.5281/zenodo.24708014).
  Zenodo license: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  The 38D code builds on Qihong Lin's [3,088-word code](https://arxiv.org/abs/2611.03682),
  also CC BY 4.0; the other code seeds are credited in the Zenodo record and
  [Brouwer's tables](https://aeb.win.tue.nl/codes/Andw.html).
- The submission archives retain the predecessor's original MIT license and
  attribution. See each upstream README for credits and construction details.
