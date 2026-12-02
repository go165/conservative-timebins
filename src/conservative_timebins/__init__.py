"""Conservative rebinning for observations with explicit integer time bounds."""

from __future__ import annotations

import math
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral, Real
from typing import Literal

__all__ = ["RebinResult", "rebin"]

_Interval = tuple[int, int]
_Kind = Literal["total", "mean"]
_Term = tuple[float, int, int]


@dataclass(frozen=True)
class RebinResult:
    """Rebinned values and exact exposure durations in target order."""

    values: tuple[float, ...]
    covered_duration: tuple[int, ...]
    target_duration: tuple[int, ...]

    @property
    def coverage(self) -> tuple[float, ...]:
        """Return the fraction of each target interval with valid observations."""
        return tuple(
            covered / width
            for covered, width in zip(
                self.covered_duration, self.target_duration, strict=True
            )
        )

    @property
    def uncovered_duration(self) -> tuple[int, ...]:
        """Return the exact duration with no valid observations in each target."""
        return tuple(
            width - covered
            for covered, width in zip(
                self.covered_duration, self.target_duration, strict=True
            )
        )


def _checked_bounds(bounds: Iterable[_Interval], name: str) -> list[_Interval]:
    result = []
    for index, bounds_pair in enumerate(bounds):
        try:
            raw_start, raw_stop = bounds_pair
        except (ValueError, TypeError) as exc:
            raise ValueError(
                f"{name}[{index}] must be a pair of integer bounds"
            ) from exc
        if any(
            isinstance(bound, bool) or not isinstance(bound, Integral)
            for bound in (raw_start, raw_stop)
        ):
            raise TypeError(f"{name}[{index}] bounds must be integers")
        start, stop = int(raw_start), int(raw_stop)
        if start >= stop:
            raise ValueError(f"{name}[{index}] must have positive duration")
        if result and start < result[-1][1]:
            raise ValueError(
                f"{name}[{index}] is unsorted or overlaps a previous interval"
            )
        result.append((start, stop))
    return result


def _checked_values(
    values: Iterable[Real | None], mask: Iterable[bool] | None, size: int
) -> list[float | None]:
    values = tuple(values)
    if len(values) != size:
        raise ValueError("values must contain one entry per source interval")
    flags = (False,) * size if mask is None else tuple(mask)
    if len(flags) != size:
        raise ValueError("mask must contain one entry per source interval")

    result = []
    for index, (value, masked) in enumerate(zip(values, flags, strict=True)):
        if not isinstance(masked, bool):
            raise TypeError(f"mask[{index}] must be a bool")
        if masked or value is None:
            result.append(None)
            continue
        if isinstance(value, bool) or not isinstance(value, Real):
            raise TypeError(f"values[{index}] must be a real number or None")
        try:
            numeric = float(value)
        except OverflowError as exc:
            raise OverflowError(f"values[{index}] exceeds the float64 range") from exc
        if math.isinf(numeric):
            raise ValueError(f"values[{index}] must be finite or NaN")
        result.append(None if math.isnan(numeric) else numeric)
    return result


def _aggregate(terms: list[_Term], kind: _Kind, covered: int) -> float:
    rounded = []
    use_exact = False
    for value, overlap, width in terms:
        numerator, denominator = value.as_integer_ratio()
        normalizer = covered if kind == "mean" else width
        # Integer division rounds once and handles durations beyond float64 range.
        weighted = (numerator * overlap) / (denominator * normalizer)
        rounded.append(weighted)
        if value and abs(weighted) < sys.float_info.min:
            use_exact = True

    if not use_exact:
        try:
            return math.fsum(rounded)
        except OverflowError:
            # Large intermediate sums may cancel to a representable result.
            pass

    exact = sum(
        Fraction.from_float(value) * overlap / (covered if kind == "mean" else width)
        for value, overlap, width in terms
    )
    return float(exact)


def rebin(
    source_bounds: Iterable[_Interval],
    target_bounds: Iterable[_Interval],
    values: Iterable[Real | None],
    *,
    kind: _Kind,
    mask: Iterable[bool] | None = None,
    min_coverage: Real = 0,
) -> RebinResult:
    """Rebin one series, using half-open intervals in a common integer unit.

    For ``kind="total"``, distribute each source total in proportion to the
    fraction of its interval overlapping the target. For ``kind="mean"``,
    weight each source mean by its valid overlap and divide by observed
    duration. None, NaN, and true mask flags omit the source interval.

    Set ``min_coverage`` in [0, 1] to suppress values below that coverage.
    Zero-length observed coverage gives NaN at every threshold. The result
    still reports the exact observed and target durations.
    """
    if kind not in ("total", "mean"):
        raise ValueError("kind must be 'total' or 'mean'")
    if isinstance(min_coverage, bool) or not isinstance(min_coverage, Real):
        raise TypeError("min_coverage must be a real number")
    if not 0 <= min_coverage <= 1:
        raise ValueError("min_coverage must be between 0 and 1")
    threshold = Fraction(str(min_coverage))

    source = _checked_bounds(source_bounds, "source_bounds")
    targets = _checked_bounds(target_bounds, "target_bounds")
    measurements = _checked_values(values, mask, len(source))
    values_out = []
    covered_durations = []
    target_durations = []

    source_index = 0
    for start, stop in targets:
        while source_index < len(source) and source[source_index][1] <= start:
            source_index += 1

        terms = []
        covered = 0
        while source_index < len(source) and source[source_index][0] < stop:
            source_start, source_stop = source[source_index]
            value = measurements[source_index]
            if value is not None:
                overlap = min(stop, source_stop) - max(start, source_start)
                covered += overlap
                terms.append((value, overlap, source_stop - source_start))
            if source_stop > stop:
                break
            source_index += 1

        target_width = stop - start
        meets_threshold = (
            covered * threshold.denominator >= target_width * threshold.numerator
        )
        values_out.append(
            _aggregate(terms, kind, covered)
            if covered and meets_threshold
            else math.nan
        )
        covered_durations.append(covered)
        target_durations.append(target_width)

    return RebinResult(
        tuple(values_out), tuple(covered_durations), tuple(target_durations)
    )
