import subprocess

import pytest
from recap_test_support import (
    DIFFREPS_ONE,
    DIFFREPS_ORIGINAL,
    DIFFREPS_REMIX,
    GENERIC_HEADER,
    GENERIC_ONE,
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
    write_table,
)


def run_recap(directory, header, original, remixes, bootstrap, delim, software, pcol):
    directory.mkdir(exist_ok=True)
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
                       [DIFFREPS_REMIX], 1, "t", "D", 3)
    kept_rows = [DIFFREPS_ORIGINAL[i] for i in (0, 2, 3)]
    assert_recalibrated(result, [], kept_rows, TAB, DIFFREPS_ONE)


def test_each_remix_table_counts_once(tmp_path):
    split = run_recap(tmp_path / "split", GENERIC_HEADER, GENERIC_ORIGINAL,
                      GENERIC_REMIXES, 2, "c", "O", 2)
    pooled = run_recap(tmp_path / "pooled", GENERIC_HEADER, GENERIC_ORIGINAL,
                       [sum(GENERIC_REMIXES, [])], 1, "c", "O", 2)
    assert split.read_text(encoding="ascii") == pooled.read_text(encoding="ascii")
