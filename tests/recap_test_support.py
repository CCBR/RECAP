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
DIFFREPS_REMIX = ["r1\tUp\t0.01", "r2\tDown\t0.001", "r3\tUp\t0.1"]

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


def read_remixed_libraries(remix, bootstrap):
    return tuple(
        (remix / f"{name}.bootstrap_{bootstrap}.bed").read_text(encoding="ascii").splitlines()
        for name in ("treatment", "control")
    )


def assert_recalibrated(path, header, rows, sep, values):
    lines = path.read_text(encoding="ascii").splitlines()
    if header:
        assert lines[:len(header)] == header[:-1] + [sep.join(
            [header[-1], "RECAP", "BH(RECAP)", ""],
        )]
    data = [line.split(sep) for line in lines[len(header):]]
    assert [sep.join(row[:-3]) for row in data] == rows
    assert [row[-1] for row in data] == [""] * len(rows)
    assert len(data) == len(values)
    for row, expected in zip(data, values):
        assert [float(value) for value in row[-3:-1]] == pytest.approx(
            expected, rel=1e-12, abs=1e-14,
        )
