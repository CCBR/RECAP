## RECAP development version

## RECAP 0.4.0

- Add `--genome` to `RECAP_SICER.sh` for running SICER2 on genomes other than hg38. (#14, @kelly-sovacool)
- Fix `RECAP.pl` so each re-mix table counts once when `--bootstrap` is greater than 1. Earlier tables were counted more than once, which changed the recalibrated p-values. (#16, @kelly-sovacool)
- Add `--seed` (`-s`) to `RECAP_SICER.sh` and `RECAP_diffReps.sh` so SICER and diffReps remixes are reproducible. (#15, @kelly-sovacool)
- Fix `RECAP_Re-Mix.sh` so each bootstrap uses a different random stream; previously every bootstrap was identical when a seed was set. Runs with the same seed still reproduce each bootstrap, and `bootstrap_1` is unchanged. (#13, @kelly-sovacool)

## RECAP [0.3.3](https://hub.docker.com/layers/nciccbr/recap/0.3.3/images/sha256-1e475b44f9b7cc9e55b62f9c2a555aa108da446893149bd5f65e49bfce93395b) (2026-12-23, [`41c8d34`](https://github.com/CCBR/RECAP/commit/41c8d34097))

- Fix SICER and diffReps recalibration so both wrappers can find `RECAP.pl` on `PATH`. (#7, @kelly-sovacool)
- Fix `RECAP_SICER.sh` so it runs the SICER2 `sicer` command installed in the Docker image. (#7, @kelly-sovacool)
- Fix `RECAP_MACS.sh` and `RECAP_Re-Mix.sh` so they read the treatment and control BED files from `--input` instead of the working directory. (#7, @kelly-sovacool)
- Add `--chrlen` to `RECAP_diffReps.sh` for running diffReps on genomes other than hg19. (#7, @kelly-sovacool)
- Add diffReps 1.55.6 to the Docker image and pin MACS2 2.2.9.1 and SICER2 1.0.3. (#7, @kelly-sovacool)
- Remix runs now work when the output directory differs from the working directory, and `RECAP_MACS.sh` stops if remixing fails. ([`3077121`](https://github.com/CCBR/RECAP/commit/3077121a92d63be0def0e6738c7ae5a7e9ac57cb), 2026-12-23; [#5](https://github.com/CCBR/RECAP/pull/5), @kelly-sovacool)

## RECAP [0.3.2](https://hub.docker.com/layers/nciccbr/recap/0.3.2/images/sha256-ab39bf8c84a5214631e76192f041bd9448abad0f0b7b4931537792754f28350f) (2025-04-08, [`2b1e10c`](https://github.com/CCBR/RECAP/commit/2b1e10c823))

- `RECAP_MACS.sh` now locates the remix and recalibration scripts through `PATH`.
- Known issue: the remix script can exit successfully but leave empty remix BED files. It writes its temporary file to the output directory, then looks for it in the working directory. Use `0.3.0` for MACS2 runs that need working remixes.

## RECAP [0.3.1](https://hub.docker.com/layers/nciccbr/recap/0.3.1/images/sha256-6e9e2affcc0c11525aa85444b8f85753022f79d51aee086cb487f4f6025c00a2) (2025-01-22, [`b4613b0`](https://github.com/CCBR/RECAP/commit/b4613b09f3))

- The Docker image now includes SICER2.
- Include the original MIT license. (#3, @kelly-sovacool)
- Known issue: `RECAP_MACS.sh` can fail to find `RECAP.pl` when run outside the RECAP installation directory.

## RECAP [0.3.0](https://hub.docker.com/layers/nciccbr/recap/0.3.0/images/sha256-f1e057558399313b9b682a9318faf33004826dca17a7e8582b14c4d942497807) (2024-12-11, [`e37780e`](https://github.com/CCBR/RECAP/commit/e37780e640))

- Add `--seed` (`-s`) to make MACS2 remixes reproducible. (#2, @kelly-sovacool)
