import pytest
from recap_test_support import write_table


@pytest.fixture
def bed_libraries(tmp_path):
    treatment = ["chr1\t0\t10\t.\t0\t+", "chr1\t10\t20\t.\t0\t+", "chr1\t20\t30\t.\t0\t+"]
    control = ["chr1\t30\t40\t.\t0\t-", "chr1\t40\t50\t.\t0\t-"]
    write_table(tmp_path / "treatment.bed", [], treatment)
    write_table(tmp_path / "control.bed", [], control)
    return treatment, control
