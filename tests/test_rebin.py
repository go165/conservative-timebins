import math
import random
import sys
import unittest
from fractions import Fraction

from conservative_timebins import rebin


class RebinTests(unittest.TestCase):
    def test_totals_follow_overlap_and_report_gaps(self):
        result = rebin(
            [(0, 60), (60, 180), (240, 300)],
            [(0, 90), (90, 180), (180, 300)],
            [6, 12, 3],
            kind="total",
        )
        self.assertEqual(result.values, (9.0, 9.0, 3.0))
        self.assertEqual(result.target_duration, (90, 90, 120))
        self.assertEqual(result.covered_duration, (90, 90, 60))
        self.assertEqual(result.uncovered_duration, (0, 0, 60))
        self.assertEqual(result.coverage, (1.0, 1.0, 0.5))

    def test_mean_uses_only_observed_duration(self):
        source = [(0, 60), (90, 120)]
        target = [(0, 120)]
        result = rebin(source, target, [100, 220], kind="mean", min_coverage=0.75)
        self.assertEqual(result.values, (140.0,))
        self.assertEqual(result.covered_duration, (90,))
        censored = rebin(source, target, [100, 220], kind="mean", min_coverage=0.8)
        self.assertTrue(math.isnan(censored.values[0]))
        self.assertEqual(censored.coverage, result.coverage)

    def test_none_nan_and_mask_provide_no_coverage(self):
        result = rebin(
            [(0, 1), (1, 2), (2, 3), (3, 4)],
            [(0, 4), (4, 5)],
            [0, None, math.nan, math.inf],
            kind="total",
            mask=[False, False, False, True],
        )
        self.assertEqual(result.values[0], 0.0)
        self.assertTrue(math.isnan(result.values[1]))
        self.assertEqual(result.covered_duration, (1, 0))
        self.assertEqual(result.coverage, (0.25, 0.0))

    def test_half_open_boundaries_and_empty_grids(self):
        result = rebin([(0, 2)], [(-1, 0), (0, 2), (2, 3)], [4], kind="total")
        self.assertTrue(math.isnan(result.values[0]))
        self.assertEqual(result.values[1], 4.0)
        self.assertTrue(math.isnan(result.values[2]))
        self.assertEqual(result.covered_duration, (0, 2, 0))
        empty_targets = rebin([(0, 1)], [], [2], kind="mean")
        self.assertEqual(empty_targets.target_duration, ())
        empty_sources = rebin([], [(0, 1)], [], kind="mean")
        self.assertEqual(empty_sources.uncovered_duration, (1,))
        self.assertTrue(math.isnan(empty_sources.values[0]))

    def test_conservation_across_a_nonuniform_partition(self):
        source = [(-2, 1), (1, 4), (7, 11)]
        target = [(-4, 0), (0, 3), (3, 8), (8, 12)]
        totals = [9.0, -6.0, 12.0]
        result = rebin(source, target, totals, kind="total")
        self.assertEqual(result.values, (6.0, -1.0, 1.0, 9.0))
        self.assertEqual(math.fsum(result.values), math.fsum(totals))
        self.assertEqual(sum(result.covered_duration), 10)

    def test_integer_translation_does_not_change_output(self):
        epoch = 2**105
        shifted = rebin(
            [(epoch - 3, epoch), (epoch + 1, epoch + 3)],
            [(epoch - 1, epoch + 2), (epoch + 2, epoch + 4)],
            [9, 18],
            kind="total",
        )
        self.assertEqual(shifted.values, (12.0, 9.0))
        self.assertEqual(shifted.covered_duration, (2, 1))
        self.assertEqual(shifted.target_duration, (3, 2))

    def test_threshold_uses_integer_duration_and_includes_exact_boundary(self):
        almost_full = rebin(
            [(0, 2**64 - 1)],
            [(0, 2**64)],
            [1],
            kind="total",
            min_coverage=1,
        )
        self.assertEqual(almost_full.coverage, (1.0,))
        self.assertEqual(almost_full.uncovered_duration, (1,))
        self.assertTrue(math.isnan(almost_full.values[0]))
        for width, threshold in ((10, 0.1), (3, Fraction(1, 3))):
            with self.subTest(width=width):
                exact = rebin(
                    [(0, 1)], [(0, width)], [1], kind="mean", min_coverage=threshold
                )
                self.assertEqual(exact.values, (1.0,))

    def test_weighted_values_across_extreme_magnitudes(self):
        very_long = rebin([(0, 10**400)], [(0, 1)], [1e300], kind="total")
        self.assertEqual(very_long.values, (1e-100,))

        smallest = math.ulp(0.0)
        subnormal = rebin(
            [(0, 3), (3, 6)], [(2, 4)], [smallest, smallest], kind="total"
        )
        self.assertEqual(subnormal.values, (smallest,))

        max_float = sys.float_info.max
        cancellation = rebin(
            [(0, 1), (1, 2), (2, 3)],
            [(0, 3)],
            [max_float, max_float, -max_float],
            kind="total",
        )
        self.assertEqual(cancellation.values, (max_float,))
        top_mean = rebin(
            [(0, 2), (2, 3)], [(0, 3)], [max_float, max_float], kind="mean"
        )
        self.assertEqual(top_mean.values, (max_float,))
        with self.assertRaises(OverflowError):
            rebin([(0, 1), (1, 2)], [(0, 2)], [max_float, max_float], kind="total")

    def test_rejects_invalid_or_ambiguous_input(self):
        for bounds in (
            [(0, 0)],
            [(1, -1)],
            [(2, 3), (0, 1)],
            [(0, 2), (1, 3)],
        ):
            with self.subTest(bounds=bounds), self.assertRaises(ValueError):
                rebin(bounds, [(0, 2)], [1] * len(bounds), kind="total")
            with self.subTest(target=bounds), self.assertRaises(ValueError):
                rebin([(0, 2)], bounds, [1], kind="total")
        invalid_examples = (
            ([(0.0, 1)], [3], {}, TypeError),
            ([(False, 1)], [3], {}, TypeError),
            ([(0, 1)], ["3"], {}, TypeError),
            ([(0, 1)], [], {}, ValueError),
            ([(0, 1)], [math.inf], {}, ValueError),
            ([(0, 1)], [1], {"mask": [1]}, TypeError),
            ([(0, 1)], [1], {"mask": []}, ValueError),
            ([(0, 1)], [1], {"min_coverage": 1.01}, ValueError),
            ([(0, 1)], [1], {"min_coverage": math.nan}, ValueError),
        )
        for source, values, kwargs, error in invalid_examples:
            with (
                self.subTest(source=source, values=values, kwargs=kwargs),
                self.assertRaises(error),
            ):
                rebin(source, [(0, 1)], values, kind="total", **kwargs)
        with self.assertRaises(ValueError):
            rebin([(0, 1)], [(0, 1)], [1], kind="sum")


class IndependentOracleTests(unittest.TestCase):
    @staticmethod
    def grid(rng):
        intervals = []
        stop = rng.randint(-8, 3)
        for _ in range(rng.randrange(15)):
            start = stop + rng.randrange(4)
            stop = start + rng.randint(1, 8)
            intervals.append((start, stop))
        return intervals

    @staticmethod
    def clock_oracle(source, target, values, mask, kind, threshold):
        # Expand each clock tick independently, with no overlap formula or sweep.
        clock = {}
        for (start, stop), value, missing in zip(source, values, mask, strict=True):
            if missing or value is None or math.isnan(value):
                continue
            cell_value = Fraction(value)
            if kind == "total":
                cell_value /= len(range(start, stop))
            for tick in range(start, stop):
                clock[tick] = cell_value

        for start, stop in target:
            observations = [clock[tick] for tick in range(start, stop) if tick in clock]
            count = len(observations)
            area = Fraction(count, len(range(start, stop)))
            if count == 0 or area < threshold:
                yield math.nan, count
            else:
                exact = sum(observations)
                if kind == "mean":
                    exact /= count
                yield float(exact), count

    def test_random_gapped_grids_against_exact_per_tick_reference(self):
        rng = random.Random(20261202)
        for case in range(300):
            source, target = self.grid(rng), self.grid(rng)
            values = [
                rng.choice([None, math.nan, rng.randint(-33, 33) / 4]) for _ in source
            ]
            mask = [rng.randrange(7) == 0 for _ in source]
            for kind in ("total", "mean"):
                threshold = rng.choice(
                    [Fraction(), Fraction(1, 3), Fraction(3, 4), Fraction(1)]
                )
                with self.subTest(case=case, kind=kind, threshold=threshold):
                    actual = rebin(
                        source,
                        target,
                        values,
                        kind=kind,
                        mask=mask,
                        min_coverage=threshold,
                    )
                    expected = list(
                        self.clock_oracle(source, target, values, mask, kind, threshold)
                    )
                    self.assertEqual(
                        actual.covered_duration, tuple(count for _, count in expected)
                    )
                    self.assertEqual(
                        actual.target_duration,
                        tuple(len(range(a, b)) for a, b in target),
                    )
                    for result, (oracle, _) in zip(
                        actual.values, expected, strict=True
                    ):
                        if math.isnan(oracle):
                            self.assertTrue(math.isnan(result))
                        else:
                            self.assertTrue(
                                math.isclose(
                                    result, oracle, rel_tol=1e-14, abs_tol=1e-14
                                )
                            )

    def test_random_full_partitions_conserve_observed_totals_and_integrated_means(self):
        rng = random.Random(44012)
        for case in range(100):
            source = self.grid(rng)
            if not source:
                continue
            boundaries = sorted(
                {source[0][0], source[-1][1]}
                | {rng.randint(source[0][0], source[-1][1]) for _ in range(10)}
            )
            targets = list(zip(boundaries[:-1], boundaries[1:], strict=True))
            values = [rng.randint(-100, 100) / 4 for _ in source]
            mask = [rng.randrange(3) == 0 for _ in source]
            valid = [
                (b - a, x)
                for (a, b), x, missing in zip(source, values, mask)
                if not missing
            ]
            with self.subTest(case=case):
                totals = rebin(source, targets, values, kind="total", mask=mask)
                means = rebin(source, targets, values, kind="mean", mask=mask)
                self.assertEqual(
                    sum(totals.covered_duration), sum(width for width, _ in valid)
                )
                self.assertEqual(means.covered_duration, totals.covered_duration)
                total = math.fsum(x for x in totals.values if not math.isnan(x))
                energy = math.fsum(
                    x * width
                    for x, width in zip(means.values, means.covered_duration)
                    if width
                )
                self.assertAlmostEqual(total, math.fsum(x for _, x in valid), places=11)
                self.assertAlmostEqual(
                    energy, math.fsum(width * x for width, x in valid), places=11
                )


if __name__ == "__main__":
    unittest.main()
