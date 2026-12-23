# Changelog

These versions refer to the [`nciccbr/recap` Docker images](https://hub.docker.com/r/nciccbr/recap/tags).

## Unreleased

## [0.3.2](https://github.com/CCBR/RECAP/commit/2b1e10c823) - 2025-04-08

- Update how `RECAP_MACS.sh` invokes the remix and recalibration scripts.
- Known issue: the remix script writes its temporary file under the output directory but reads it from the working directory. It can exit successfully with empty remix BED files. Use `0.3.0` for MACS2 runs that need working remixes.

## [0.3.1](https://github.com/CCBR/RECAP/commit/b4613b09f3) - 2025-01-22

- Add SICER2 to the image.
- Include the original MIT license. (#3, @kelly-sovacool)
- Known issue: `RECAP_MACS.sh` can fail to find `RECAP.pl` when run outside the RECAP installation directory.

## [0.3.0](https://github.com/CCBR/RECAP/commit/e37780e640) - 2024-12-11

- Add `--seed` (`-s`) to make MACS2 remixes reproducible. (#2, @kelly-sovacool)
