"""Run two synthetic examples with the installed package."""

from . import rebin


def main() -> None:
    rainfall = rebin(
        [(0, 60), (60, 180), (240, 300)],
        [(0, 90), (90, 180), (180, 300)],
        [6, 12, 3],
        kind="total",
    )
    print("Observed rainfall totals (mm)", rainfall.values)
    print("Rainfall coverage", rainfall.coverage)
    print("Uncovered rainfall duration (s)", rainfall.uncovered_duration)

    power = rebin([(0, 60), (90, 120)], [(0, 120)], [100, 220], kind="mean")
    print("Average power in observed time (W)", power.values[0])
    print("Power coverage", power.coverage[0])


if __name__ == "__main__":
    main()
