import os
import subprocess

import pytest
from recap_test_support import ROOT, read_remixed_libraries, write_table


@pytest.mark.parametrize(("method", "counts"), [("unequal", (3, 2)), ("equal", (2, 3))])
def test_remix_preserves_reads_and_cleans_up(tmp_path, bed_libraries, method, counts):
    output = tmp_path / f"output {method}"
    output.mkdir()
    subprocess.run(
        ["bash", ROOT / "RECAP_Re-Mix.sh", "-i", tmp_path, "-t", "treatment.bed",
         "-c", "control.bed", "-o", output, "-m", method, "-b", "2", "--seed", "20241211"],
        cwd=output, env=dict(os.environ, TERM="dumb"), check=True, timeout=30,
    )

    treatment, control = bed_libraries
    remix = output / "re-mix"
    for bootstrap in (1, 2):
        mixed_treatment, mixed_control = read_remixed_libraries(remix, bootstrap)
        assert (len(mixed_treatment), len(mixed_control)) == counts
        assert sorted(mixed_treatment + mixed_control) == sorted(treatment + control)
        assert not (remix / f"treatment.bootstrap_{bootstrap}.tmp").exists()


def test_remix_bootstraps_differ_but_are_reproducible(tmp_path):
    treatment = [f"chr1\t{i}\t{i + 1}\tt{i}\t0\t+" for i in range(200)]
    control = [f"chr2\t{i}\t{i + 1}\tc{i}\t0\t-" for i in range(100)]
    write_table(tmp_path / "treatment.bed", [], treatment)
    write_table(tmp_path / "control.bed", [], control)

    runs = []
    for run in ("first", "second"):
        output = tmp_path / run
        output.mkdir()
        subprocess.run(
            ["bash", ROOT / "RECAP_Re-Mix.sh", "-i", tmp_path, "-t", "treatment.bed",
             "-c", "control.bed", "-o", output, "-m", "unequal", "-b", "3", "-s", "7"],
            cwd=output, env=dict(os.environ, TERM="dumb"), check=True, timeout=30,
        )
        runs.append([read_remixed_libraries(output / "re-mix", b) for b in (1, 2, 3)])

    assert runs[0] == runs[1]
    for mixed_treatment, mixed_control in runs[0]:
        assert (len(mixed_treatment), len(mixed_control)) == (200, 100)
    treatment_sets = [frozenset(mixed_treatment) for mixed_treatment, _ in runs[0]]
    assert len(set(treatment_sets)) == 3
