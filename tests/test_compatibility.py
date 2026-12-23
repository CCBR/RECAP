import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

TAB = "\t"
GENERIC_HEADER = ["peak,pvalue"]
GENERIC_ORIGINAL = ["d,0.9", "b,0.07", "a,0.002", "e,0.07", "c,0.03"]
GENERIC_REMIXES = [
    ["r1,0.02", "r2,0.07", "r3,0.07", "r4,0.2"],
    ["r1,0.003", "r2,0.09", "r3,0.4"],
]
MACS_HEADER = [
    "# Synthetic MACS2 peaks",
    "chr\tstart\tend\tlength\tabs_summit\tpileup\t-log10(pvalue)",
]


def macs_rows(scores):
    return [
        f"chr1\t{start}\t{start + 100}\t100\t{start + 50}\t10\t{score}"
        for start, score in enumerate(scores, start=1)
    ]


MACS_ORIGINAL = macs_rows(["0.25", "2", "4", "2", "1.5"])
MACS_REMIXES = [macs_rows(["3", "2", "2", "1"]), macs_rows(["3.5", "1.75", "0.5"])]
DIFFREPS_ORIGINAL = ["a\tUp\t0.001", "b\tDown\t0.0001", "c\tUp\t0.04", "d\tUp\t0.4"]

# RECAP and BH(RECAP), in original row order, from theodorejperkins/RECAP at ec20038.
GENERIC_ONE = [(1, 1), (0.8, 1), (0.22, 1), (0.8, 1), (0.48, 1)]
GENERIC_TWO = [
    (1, 1),
    (0.666666666666667, 0.833333333333333),
    (0.138888888888889, 0.694444444444444),
    (0.666666666666667, 0.833333333333333),
    (0.4, 0.833333333333333),
]
MACS_TWO = [
    (1, 1),
    (0.666666666666667, 0.972569662806229),
    (0.10968564716807, 0.548428235840349),
    (0.666666666666667, 0.972569662806229),
    (0.778055730244984, 0.972569662806229),
]
DIFFREPS_ONE = [(0.366666666666667, 1), (0.777777777777778, 1), (1, 1)]


def write_table(path, header, rows):
    path.write_text("\n".join(header + rows) + "\n", encoding="ascii")


@pytest.fixture
def bed_libraries(tmp_path):
    treatment = ["chr1\t0\t10\t.\t0\t+", "chr1\t10\t20\t.\t0\t+", "chr1\t20\t30\t.\t0\t+"]
    control = ["chr1\t30\t40\t.\t0\t-", "chr1\t40\t50\t.\t0\t-"]
    write_table(tmp_path / "treatment.bed", [], treatment)
    write_table(tmp_path / "control.bed", [], control)
    return treatment, control


def read_remixed_libraries(remix, bootstrap):
    return tuple(
        (remix / f"{name}.bootstrap_{bootstrap}.bed").read_text(encoding="ascii").splitlines()
        for name in ("treatment", "control")
    )


def run_recap(directory, header, original, remixes, bootstrap, delim, software, pcol):
    write_table(directory / "original", header, original)
    for i, rows in enumerate(remixes, start=1):
        write_table(directory / f"null.bootstrap_{i}", header, rows)

    subprocess.run(
        ["perl", ROOT / "RECAP.pl", "--dirOrig", directory, "--nameOrig", "original",
         "--dirRemix", directory, "--nameRemix", "null", "--dirOutput", directory,
         "--nameOutput", "result", "--bootstrap", str(bootstrap), "--header",
         str(len(header)), "--pvalCol", str(pcol), "--delim", delim, "--software", software],
        check=True, timeout=30,
    )
    return directory / "result"


def assert_recalibrated(path, header, rows, sep, values):
    lines = path.read_text(encoding="ascii").splitlines()
    if header:
        assert lines[:len(header)] == header[:-1] + [sep.join(
            [header[-1], "RECAP", "BH(RECAP)", ""],
        )]
    data = [line.split(sep) for line in lines[len(header):]]
    assert [sep.join(row[:-3]) for row in data] == rows
    assert [row[-1] for row in data] == [""] * len(rows)
    for row, expected in zip(data, values, strict=True):
        assert [float(value) for value in row[-3:-1]] == pytest.approx(
            expected, rel=1e-12, abs=1e-14,
        )


@pytest.mark.parametrize("bootstrap", [1, 2])
def test_generic_csv(tmp_path, bootstrap):
    result = run_recap(tmp_path, GENERIC_HEADER,
                       GENERIC_ORIGINAL, GENERIC_REMIXES, bootstrap, "c", "O", 2)
    expected = GENERIC_ONE if bootstrap == 1 else GENERIC_TWO
    assert_recalibrated(result, GENERIC_HEADER, GENERIC_ORIGINAL, ",", expected)


def test_macs_scores(tmp_path):
    result = run_recap(tmp_path, MACS_HEADER, MACS_ORIGINAL,
                       MACS_REMIXES, 2, "t", "M", 7)
    assert_recalibrated(result, MACS_HEADER, MACS_ORIGINAL, TAB, MACS_TWO)


def test_diffreps_filters_downregulated_peaks(tmp_path):
    result = run_recap(tmp_path, [], DIFFREPS_ORIGINAL,
                       [["r1\tUp\t0.01", "r2\tDown\t0.001", "r3\tUp\t0.1"]],
                       1, "t", "D", 3)
    kept_rows = [DIFFREPS_ORIGINAL[i] for i in (0, 2, 3)]
    assert_recalibrated(result, [], kept_rows, TAB, DIFFREPS_ONE)


@pytest.mark.parametrize(("method", "counts"), [("unequal", (3, 2)), ("equal", (2, 3))])
def test_remix_preserves_reads_and_cleans_up(tmp_path, bed_libraries, method, counts):
    output = tmp_path / f"output {method}"
    output.mkdir()
    subprocess.run(
        ["bash", ROOT / "RECAP_Re-Mix.sh", "-i", tmp_path, "-t", "treatment.bed",
         "-c", "control.bed", "-o", output, "-m", method, "-b", "2", "--seed", "20241211"],
        cwd=tmp_path, env=dict(os.environ, TERM="dumb"), check=True, timeout=30,
    )

    treatment, control = bed_libraries
    remix = output / "re-mix"
    for bootstrap in (1, 2):
        mixed_treatment, mixed_control = read_remixed_libraries(remix, bootstrap)
        assert (len(mixed_treatment), len(mixed_control)) == counts
        assert sorted(mixed_treatment + mixed_control) == sorted(treatment + control)
        assert not (remix / f"treatment.bootstrap_{bootstrap}.tmp").exists()


def test_macs_wrapper_stops_when_remixing_fails(tmp_path, bed_libraries):
    output = tmp_path / "blocked"
    output.mkdir()
    (output / "re-mix").touch()
    env = dict(os.environ, TERM="dumb", PATH=os.pathsep.join([str(ROOT), os.environ["PATH"]]))
    process = subprocess.run(
        ["bash", ROOT / "RECAP_MACS.sh", "-i", tmp_path, "-t", "treatment.bed",
         "-c", "control.bed", "-o", output, "-b", "1", "-e", "31", "--seed", "20241211"],
        cwd=tmp_path, env=env, capture_output=True, text=True, timeout=30, check=False,
    )

    log = process.stdout + process.stderr
    assert process.returncode != 0, log
    assert not (output / "MACS_original").exists(), log


def test_macs_wrapper(tmp_path, bed_libraries):
    output = tmp_path / "out"
    output.mkdir()
    treatment, control = bed_libraries

    write_table(tmp_path / "treatment_peaks.xls", MACS_HEADER, MACS_ORIGINAL)
    for i, rows in enumerate(MACS_REMIXES, start=1):
        write_table(tmp_path / f"treatment.bootstrap_{i}_peaks.xls", MACS_HEADER, rows)

    # Replay the peak tables used to capture the upstream oracle without requiring MACS2.
    macs2 = tmp_path / "macs2"
    macs2.write_text("""#!/usr/bin/env bash
set -euo pipefail
test "$#" -eq 11
test "$1 $2 $4 $6 $7 $8 ${10}" = 'callpeak -t -c --pvalue 0.10 -n --outdir'
test -s "$3" && test -s "$5" || { echo 'MACS2 fixture received an empty BED' >&2; exit 1; }
mkdir -p "${11}"
cp "$PEAK_FIXTURES/${9}_peaks.xls" "${11}/"
touch "${11}/${9}_peaks.narrowPeak"
""", encoding="ascii")
    macs2.chmod(0o755)
    env = dict(os.environ, TERM="dumb", PEAK_FIXTURES=str(tmp_path),
               PATH=os.pathsep.join(map(str, [tmp_path, ROOT, os.environ["PATH"]])))
    command = ["bash", ROOT / "RECAP_MACS.sh", "-i", tmp_path, "-t", "treatment.bed",
               "-c", "control.bed", "-o", output, "-b", "2", "-e", str(len(MACS_HEADER)),
               "--seed", "20241211"]
    process = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True,
                             text=True, timeout=30, check=False)
    log = process.stdout + process.stderr
    result = output / "MACS_RECAP/treatment.RECAP.bootstrap_2_peaks.xls"
    assert process.returncode == 0 and result.is_file(), log

    for i in (1, 2):
        mixed_treatment, mixed_control = read_remixed_libraries(output / "re-mix", i)
        assert (len(mixed_treatment), len(mixed_control)) == (3, 2), log
        assert sorted(mixed_treatment + mixed_control) == sorted(treatment + control), log

    assert sorted(path.name for path in (output / "MACS_re-mix").iterdir()) == [
        "treatment.bootstrap_1_peaks.xls", "treatment.bootstrap_2_peaks.xls",
    ]
    assert_recalibrated(result, MACS_HEADER, MACS_ORIGINAL, TAB, MACS_TWO)
