# Conservative Timebins

Rebin observations with known start and end times onto a different time grid. The result gives both the rebinned measurement and the duration it represents. Use it for uneven rain-gauge accumulations, average power readings, or other interval observations with gaps.

Python 3.10 or later. The package uses only the standard library.

## Quickstart

From a checkout of this repository, install the package and run the synthetic demo.

```sh
python -m pip install .
python -m conservative_timebins
```

Three synthetic rain-gauge readings contain 6, 12, and 3 mm. The last two-minute target has only one minute of observed rainfall.

```python
from conservative_timebins import rebin

rain = rebin(
    source_bounds=[(0, 60), (60, 180), (240, 300)],
    target_bounds=[(0, 90), (90, 180), (180, 300)],
    values=[6, 12, 3],
    kind="total",
)

assert rain.values == (9.0, 9.0, 3.0)
assert rain.coverage == (1.0, 1.0, 0.5)
assert rain.covered_duration == (90, 90, 60)
assert rain.target_duration == (90, 90, 120)
assert rain.uncovered_duration == (0, 0, 60)
```

For a power series, 60 seconds at 100 W and 30 seconds at 220 W yield an observed-time mean of 140 W. A 30-second gap makes the coverage 75%.

```python
power = rebin(
    [(0, 60), (90, 120)],
    [(0, 120)],
    [100, 220],
    kind="mean",
)
assert power.values == (140.0,)
assert power.coverage == (0.75,)
```

## Intervals and measurements

Use integer ticks in one shared unit and epoch, such as seconds since a known start or nanoseconds since Unix epoch. Each interval is half-open, `[start, stop)`. Each input grid must have ascending, non-overlapping intervals of positive duration. Touching intervals and gaps are allowed. Supply one real value per source interval. Prepare datetime, timezone, and calendar conversions before passing integer bounds.

- `kind="total"` allocates each source total proportionally to the duration it overlaps the target. This assumes a uniform rate inside each source interval. For a target overlap of 30 seconds from a 120-second, 12 mm source interval, the contribution is 3 mm. A target partition covering the full source span preserves the valid input total up to floating-point rounding when no output bins are censored.
- `kind="mean"` multiplies each source mean by its overlap duration and divides their sum by the valid observed duration. This treats the mean as constant within its source interval. For power in watts and time in seconds, the numerator is observed energy in joules.
- `coverage` is valid overlap duration divided by target duration. The integer duration fields are exact. A displayed coverage can round to 1.0 even when the exact uncovered duration is positive.
- `None`, `NaN`, and a `True` entry in the optional Python boolean `mask` omit the entire source interval from both the result and its coverage. A masked entry's payload is ignored. Zero is valid data. Unmasked infinities are rejected.
- `min_coverage` defaults to zero. A bin gets NaN when its valid overlap is zero or its coverage is below the threshold. Equality passes. Coverage is reported even when the value is suppressed. Comparisons use integer durations and an exact threshold. Float thresholds use their decimal spelling, so `0.1` means one tenth. Use `Fraction(1, 3)` for an exact one-third threshold.

For NumPy masked data, pass the array's `.data` and `numpy.ma.getmaskarray(data).tolist()` as the values and mask.

## Precision and scope

The interval sweep uses a linear number of comparisons in the total number of source and target intervals. It keeps the original integer timestamp precision and avoids allocating a dense overlap matrix. Measurement inputs and outputs use binary64. Each overlap contribution uses the input float's exact binary ratio before rounding, and the bin uses compensated summation. Subnormal contributions and overflowing intermediate sums trigger a rational recalculation. An output outside the finite floating-point range raises `OverflowError`. Severe cancellation can still limit accuracy when individually rounded contributions are combined.

This package is for measurements with known durations and explicit target windows. CF cell methods define the distinction between interval sums and means. First-order conservative remapping uses the same overlap principle for spatial cells. [CF Conventions 1.13, section 7.3](https://cfconventions.org/Data/cf-conventions/cf-conventions-1.13/cf-conventions.html#cell-methods) · [ESMF conservative remapping reference](https://earthsystemmodeling.org/docs/release/ESMF_8_0_0/ESMF_refdoc.pdf#page=50)

Related tools use different inputs. xarray resamples a datetime-like coordinate at a specified frequency. Stingray provides overlap-aware light-curve rebinning to a new resolution. This package takes both grids as explicit integer bounds and returns per-target valid and uncovered durations. [xarray resample](https://docs.xarray.dev/en/stable/generated/xarray.DataArray.resample.html) · [Stingray rebin_data](https://docs.stingray.science/en/latest/api.html#stingray.utils.rebin_data)

## Tests and license

The tests include a seeded, exact reference that expands each short interval tick by tick. The GitHub Actions template builds and tests the installed wheel on Windows and Linux. Copy `ci/github-actions.yml` to `.github/workflows/ci.yml` to enable it.

```sh
python -m pip install .
python -m unittest discover -s tests -v
```

MIT. OpenAI Codex assisted with the implementation, tests, and documentation.
