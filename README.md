# hist_smooth

Python library for smoothing 1D histograms used in HEP analyses: classic Tukey running-median smoothers and a rebinning-based smoother for systematic-variation templates. It works natively with `hist` / `boost_histogram` objects and has an optional wrapper for ROOT `TH1`.

## Installation

```bash
pip install -e .
```

ROOT is optional. Without it, everything except `root_smooth_hist_general` works.

## Quickstart

```python
import hist
import boost_histogram as bh
import hist_smooth

def make_hist(values, variances):
    n = len(values)
    h = hist.Hist(hist.axis.Regular(n, 0, n), storage=bh.storage.Weight())
    h[...] = list(zip(values, variances))
    return h

hnom = make_hist([10.0, 12.0, 11.0], [10.0, 12.0, 11.0])
hsys = make_hist([11.0, 9.0, 13.0], [11.0, 9.0, 13.0])

# Systematic template smoothing (rebinning-based)
hmod = hist_smooth.smooth_hist_general(hnom, "parabolic", hsys_hist=hsys)

# Tukey smoothing of a single histogram, with one twicing pass
hsm = hist_smooth.smooth_hist_general(hnom, "353QH", twice=1)
```

`smooth_hist_general` returns a new histogram. The input is not modified.

## Implemented algorithms

### Tukey-type smoothers (`src/hist_smooth/base_smoothing.py`, `smoothing_api.py`)

Building blocks:

| Code | Operation |
|------|-----------|
| `3`, `5`, `9`, … (odd digit) | running median with that window; end rule `median` (shrinking windows) or `keep` |
| `H` | Hanning smoother, weights (¼, ½, ¼) |
| `G` | conditional Hanning, applied only where the sequence zig-zags |
| `Q` | quadratic interpolation over flat plateaus at local extrema |
| `twice=n` | twicing: re-smooth the residuals and add them back, `n` times |

Also implemented: even running medians with windows 2 and 4 (`even_median_two`, `even_median_four`).

Predefined compound smoothers: `4253H`, `353QH`, `3G53QH`, `53H`, `95H`. Any other string of these codes (for example `"3"`, `"53H"`, `"353HQ"`) is parsed and applied left to right, in the order written.

### Rebinning smoothers for systematic templates (`statistics_utils.py`)

- **`monotonic`**: the nominal/systematic ratio may have no internal extrema (`nmax = 0`).
- **`parabolic`**: at most one internal extremum (`nmax = 1`).

Procedure:
1. Compute the ratio `hsys / hnom` per bin.
2. While the ratio has more local extrema than allowed, merge the bins between the two neighbouring extrema with the smallest χ² against a flat ratio.
3. Second pass: merge bins whose relative statistical error exceeds 5 %.
4. Smooth the ratio with a (¼, ½, ¼) kernel.
5. Multiply back onto the nominal and normalise to the systematic yield.

If the whole nominal histogram has a relative statistical error above 5 %, it is treated as one bin.

### ROOT interface (`root_smoothing.py`)

`root_smooth_hist_general(th1, algorithm, hsys_hist=None, ...)` reads bin contents and errors from a `TH1`, calls the same algorithm core, and writes the result into a clone of the input.

## Validation

- **Regression tests** (`test/test.py`). `monotonic` and `parabolic` are checked against reference outputs for a fixed nominal/systematic pair.
- **ROOT-path consistency** (`test/test_root_wrapper.py`). The ROOT wrapper is run on a minimal TH1 stand-in and must reproduce the `hist`/`boost_histogram` result bin by bin for `monotonic`, `parabolic`, `353QH` and `4253H`. ROOT itself is not needed to run the test.
- **Performance** (`validation/val.py`). Runtime is benchmarked against the number of bins on Poisson-filled histograms, and a linear fit estimates the histogram size processed in ~1 s per algorithm.

```bash
pytest
python validation/val.py
```

## Examples

- `examples/smoothing_code.ipynb`: step-by-step development notebook with plots comparing the algorithms.
- `examples/prototype_uproot_zmumu.py`: early prototype on the `uproot-Zmumu.root` test dataset.

## Author

Roman Petrov ([@pingmar](https://github.com/pingmar)). Sole author: design, implementation, tests and validation.
