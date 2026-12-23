import os
import subprocess

from recap_test_support import (
    DIFFREPS_ONE,
    DIFFREPS_ORIGINAL,
    DIFFREPS_REMIX,
    GENERIC_ORIGINAL,
    GENERIC_REMIXES,
    GENERIC_TWO,
    MACS_HEADER,
    MACS_ORIGINAL,
    MACS_REMIXES,
    MACS_TWO,
    ROOT,
    TAB,
    assert_recalibrated,
    read_remixed_libraries,
    write_table,
)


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


def run_wrapper(tmp_path, wrapper, caller, caller_body, bootstrap, header, *options):
    output = tmp_path / "out"
    output.mkdir()
    stub = tmp_path / caller
    stub.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + caller_body, encoding="ascii")
    stub.chmod(0o755)
    env = dict(os.environ, TERM="dumb", PEAK_FIXTURES=str(tmp_path),
               PATH=os.pathsep.join(map(str, [tmp_path, ROOT, os.environ["PATH"]])))
    command = ["bash", ROOT / wrapper, "-i", tmp_path, "-t", "treatment.bed",
               "-c", "control.bed", "-o", output, "-b", str(bootstrap), "-e", str(header),
               *options]
    process = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True,
                             text=True, timeout=30, check=False)
    log = process.stdout + process.stderr
    assert process.returncode == 0, log
    return output, log


def test_macs_wrapper(tmp_path, bed_libraries):
    treatment, control = bed_libraries
    write_table(tmp_path / "treatment_peaks.xls", MACS_HEADER, MACS_ORIGINAL)
    for i, rows in enumerate(MACS_REMIXES, start=1):
        write_table(tmp_path / f"treatment.bootstrap_{i}_peaks.xls", MACS_HEADER, rows)

    # Replay the peak tables used to capture the upstream oracle without requiring MACS2.
    macs2 = """test "$#" -eq 11
test "$1 $2 $4 $6 $7 $8 ${10}" = 'callpeak -t -c --pvalue 0.10 -n --outdir'
test -s "$3" && test -s "$5" || { echo 'MACS2 fixture received an empty BED' >&2; exit 1; }
mkdir -p "${11}"
cp "$PEAK_FIXTURES/${9}_peaks.xls" "${11}/"
touch "${11}/${9}_peaks.narrowPeak"
"""
    output, log = run_wrapper(tmp_path, "RECAP_MACS.sh", "macs2", macs2, 2, len(MACS_HEADER),
                              "--seed", "20241211")
    result = output / "MACS_RECAP/treatment.RECAP.bootstrap_2_peaks.xls"
    assert result.is_file(), log

    for i in (1, 2):
        mixed_treatment, mixed_control = read_remixed_libraries(output / "re-mix", i)
        assert (len(mixed_treatment), len(mixed_control)) == (3, 2), log
        assert sorted(mixed_treatment + mixed_control) == sorted(treatment + control), log

    assert sorted(path.name for path in (output / "MACS_re-mix").iterdir()) == [
        "treatment.bootstrap_1_peaks.xls", "treatment.bootstrap_2_peaks.xls",
    ]
    assert_recalibrated(result, MACS_HEADER, MACS_ORIGINAL, TAB, MACS_TWO)


def test_sicer_wrapper(tmp_path, bed_libraries):
    def island_rows(rows):
        return [
            f"chr1\t{100 * i}\t{100 * (i + 1)}\t10\t5\t{row.split(',')[1]}\t2\t0.9"
            for i, row in enumerate(rows)
        ]

    original = island_rows(GENERIC_ORIGINAL)
    write_table(tmp_path / "treatment-W100-G200-islands-summary", [], original)
    for i, rows in enumerate(GENERIC_REMIXES, start=1):
        write_table(tmp_path / f"treatment.bootstrap_{i}-W100-G200-islands-summary",
                    [], island_rows(rows))

    sicer = """test "$#" -eq 20
test "$1 $3 $5 $7 $8 ${11} ${17} ${19} ${20}" = '-t -c -o -s mm10 -w -g -fdr 1'
test -s "$2" && test -s "$4" || { echo 'SICER fixture received an empty BED' >&2; exit 1; }
treatment=${2##*/}
control=${4##*/}
test "$treatment" = "treatment${control#control}"
cp "$PEAK_FIXTURES/${treatment%.bed}-W${12}-G${18}-islands-summary" "$6/"
touch "$6/${treatment%.bed}-W${12}-G${18}-FDR1-island.bed"
"""
    output, log = run_wrapper(tmp_path, "RECAP_SICER.sh", "sicer", sicer, 2, 0,
                              "--window", "100", "--gap", "200", "--genome", "mm10", "--seed", "20241211")

    assert "Random seed: 20241211" in log
    result = output / "SICER_RECAP/treatment.RECAP.bootstrap_2-W100-G200-islands-summary"
    assert result.is_file(), log
    assert sorted(path.name for path in (output / "SICER_re-mix").iterdir()) == [
        "treatment.bootstrap_1-W100-G200-islands-summary",
        "treatment.bootstrap_2-W100-G200-islands-summary",
    ]
    assert_recalibrated(result, [], original, TAB, GENERIC_TWO)


def test_diffreps_wrapper(tmp_path, bed_libraries):
    def report_rows(rows):
        return [
            f"chr1\t{100 * i}\t{100 * (i + 1)}\t{direction}\t10\t5\t10\t5\t2\t1\t0.9\t0.8\t{pvalue}\t0.9"
            for i, (_, direction, pvalue) in enumerate(row.split(TAB) for row in rows)
        ]

    header = ["# Synthetic diffReps report",
              "chr\tstart\tend\tdirection\tt1\tc1\tt2\tc2\tfold\tlog2fold\tscore\tstat\tpvalue\tfdr"]
    original = report_rows(DIFFREPS_ORIGINAL)
    write_table(tmp_path / "treatment.txt", header, original)
    write_table(tmp_path / "treatment.bootstrap_1.txt", header, report_rows(DIFFREPS_REMIX))

    diffreps = """test "$1 $3 $9 ${10} ${13}" = '--treatment --control --pval 1 --report'
test -s "$2" && test -s "$4" || { echo 'diffReps fixture received an empty BED' >&2; exit 1; }
treatment=${2##*/}
control=${4##*/}
test "$treatment" = "treatment${control#control}"
test "${14##*/}" = "${treatment%.bed}.txt"
cp "$PEAK_FIXTURES/${14##*/}" "${14}"
"""
    output, log = run_wrapper(tmp_path, "RECAP_diffReps.sh", "diffReps.pl", diffreps, 1, len(header),
                              "--seed", "20241211")
    assert "Random seed: 20241211" in log
    result = output / "diffReps_RECAP/treatment.RECAP.bootstrap_1.txt"
    assert result.is_file(), log
    assert_recalibrated(result, header, [original[i] for i in (0, 2, 3)], TAB, DIFFREPS_ONE)
