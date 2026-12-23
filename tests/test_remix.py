import os
import subprocess

import pytest
from recap_test_support import ROOT, read_remixed_libraries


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
