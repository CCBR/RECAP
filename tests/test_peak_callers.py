import os
import random
import shutil
import subprocess

import pytest
from recap_test_support import ROOT, TAB, write_table

READ_LENGTH = 50
FRAGMENT_LENGTH = 200


def bed_read(chrom, five_prime, strand):
    start = five_prime if strand == "+" else five_prime - READ_LENGTH
    return chrom, start, start + READ_LENGTH, strand


def write_libraries(directory, chroms, background, peaks, treatment_depth, control_depth):
    # Strand-shifted read clusters over uniform background, so callers can build fragment models.
    rng = random.Random(20241211)
    treatment, control = [], []
    for library in (treatment, control):
        for _ in range(background):
            chrom, size = rng.choice(chroms)
            library.append(bed_read(chrom, rng.randrange(READ_LENGTH, size), rng.choice("+-")))
    chrom = chroms[0][0]
    for center in range(1_000_000, 1_000_000 + 10_000 * peaks, 10_000):
        for library, depth in ((treatment, treatment_depth), (control, control_depth)):
            for strand in "+-":
                shift = -FRAGMENT_LENGTH // 2 if strand == "+" else FRAGMENT_LENGTH // 2
                for _ in range(depth(rng)):
                    library.append(bed_read(chrom, center + shift + round(rng.gauss(0, 30)), strand))

    for name, reads in (("treatment.bed", treatment), ("control.bed", control)):
        rows = [f"{c}\t{s}\t{e}\tread{i}\t0\t{strand}"
                for i, (c, s, e, strand) in enumerate(sorted(reads))]
        write_table(directory / name, [], rows)


def write_small_libraries(directory):
    write_libraries(directory, [("chr1", 3_000_000)], 4000, 190,
                    lambda rng: rng.randrange(10, 40), lambda rng: rng.randrange(2, 8))


def write_macs_libraries(directory):
    # MACS2 only models strand peaks with about 2 tags at this library size for the hs genome.
    chroms = [(f"chr{i}", 200_000_000) for i in range(1, 6)]
    write_libraries(directory, chroms, 400_000, 2000, lambda rng: 2, lambda rng: 0)


def run_wrapper(tmp_path, wrapper, *options, libraries=write_small_libraries, bootstrap=2):
    data = tmp_path / "data"
    output = tmp_path / "out"
    data.mkdir()
    output.mkdir()
    libraries(data)
    env = dict(os.environ, TERM="dumb", PATH=os.pathsep.join([str(ROOT), os.environ["PATH"]]))
    command = ["bash", ROOT / wrapper, "-i", data, "-t", "treatment.bed", "-c", "control.bed",
               "-o", output, "-b", str(bootstrap), *options]
    process = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True,
                             text=True, timeout=600, check=False)
    log = process.stdout + process.stderr
    assert process.returncode == 0, log
    return output, log


def data_rows(path, header):
    lines = path.read_text(encoding="ascii").splitlines()[header:]
    return [line.split(TAB) for line in lines if line]


def assert_recap_output(original, remixes, result, header, pvalue_column, log):
    original_rows = data_rows(original, header)
    assert original_rows, log
    assert len(remixes) == 2, log
    for remix in remixes:
        assert data_rows(remix, header), log

    result_rows = data_rows(result, header)
    assert result_rows, log
    assert len(result_rows) <= len(original_rows), log
    for row in result_rows:
        assert row[-1] == "", log
        pvalue, recap, bh = (float(value) for value in (row[pvalue_column - 1], *row[-3:-1]))
        assert pvalue >= 0, log
        assert 0 <= recap <= 1, log
        assert recap <= bh <= 1, log


def requires(caller):
    return pytest.mark.skipif(shutil.which(caller) is None, reason=f"{caller} is not on PATH")


@requires("macs2")
def test_macs_peak_calling(tmp_path):
    header = 31
    output, log = run_wrapper(tmp_path, "RECAP_MACS.sh", "-e", str(header), "--seed", "20241211",
                              libraries=write_macs_libraries)
    assert_recap_output(
        output / "MACS_original/treatment_peaks.xls",
        sorted((output / "MACS_re-mix").glob("treatment.bootstrap_*_peaks.xls")),
        output / "MACS_RECAP/treatment.RECAP.bootstrap_2_peaks.xls",
        header, 7, log,
    )


@requires("sicer")
def test_sicer_peak_calling(tmp_path):
    output, log = run_wrapper(tmp_path, "RECAP_SICER.sh", "-w", "200", "-g", "600", "-e", "0")
    assert_recap_output(
        output / "SICER_original/treatment-W200-G600-islands-summary",
        sorted((output / "SICER_re-mix").glob("treatment.bootstrap_*-W200-G600-islands-summary")),
        output / "SICER_RECAP/treatment.RECAP.bootstrap_2-W200-G600-islands-summary",
        0, 6, log,
    )


@requires("diffReps.pl")
def test_diffreps_peak_calling(tmp_path):
    header = 33
    # The built-in hg19 genome makes diffReps scan for several minutes per library.
    chrlen = tmp_path / "chrom.sizes"
    write_table(chrlen, [], ["chr1\t10000000"])
    output, log = run_wrapper(tmp_path, "RECAP_diffReps.sh", "-e", str(header), "--chrlen", chrlen)
    assert_recap_output(
        output / "diffReps_original/treatment.txt",
        sorted((output / "diffReps_re-mix").glob("treatment.bootstrap_*.txt")),
        output / "diffReps_RECAP/treatment.RECAP.bootstrap_2.txt",
        header, 13, log,
    )
