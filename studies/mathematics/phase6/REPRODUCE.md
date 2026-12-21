# PRE reproduction

From the repository or extracted Phase-6 root, with assertions enabled, use the following portable command.

~~~sh
python -B studies/phase6/verify.py PRE --rebuild
~~~

This checks the exact study seal and independent freeze, links, index, destinations, scientific tests and bitwise rebuild of four new figures and both PDFs. Omit --rebuild to avoid TeX. Use Python with NumPy, SciPy, pandas, Matplotlib, mpmath, pytest and Poppler. For a byte-identical render use the versions in the [environment](../../phase6/DESIGN.md), with TeX Live, BibTeX, Libertine, newtx, Source Sans Pro, hyperref and microtype.

The signed spin check also runs by itself with the Python standard library alone.

~~~sh
python -I -S -B studies/mathematics/phase6/src/spincheck.py
~~~

For the full numerical experiment set AUDIT to the authorized Helium_phase4_author_audit.zip and run in the original checkout with the existing Clarabel installation and both authorized pressure reconstruction trees.

~~~sh
.venv/bin/python -B studies/mathematics/phase6/regenerate.py --audit "$AUDIT"
~~~

The runner verifies [input digests](configs/inputs.sha256), creates a fresh scratch tree under runs/phase6, repeats the independent calculations and exact certificate checks, compares those files, replays only check.py and check_spin.py from the digest-pinned archive, compares all numerical output and rebuilds figures and reports. The author's spin guard requires a temporary CSV outside the checkout. The runner uses a fresh directory in the system temporary area for that file, copies the result into private scratch and removes the temporary directory. It never imports an unverified archive. The portable check separately regenerates the three evidence ledgers. The optional --no-build switch skips rendering during numerical work.

The [source note](literature/SOURCES.md) lists the required inputs and the earlier reconstruction route. The original pressure fits and solver are absent. Running the numerical script on the portable tree alone cannot recover those observations. The figures only require derived files. Use `python -B studies/phase6/build.py PRE` with ART6 and TEX6 set to fresh output and typesetting directories for edits.

## Table conventions

* P and integer temperature columns are hundredths of atm and K. The coarse grid has step 5, the separately labeled 250 path step 1. Accepted competitors include temperatures outside the search interval. Budget columns are counts of 10⁻¹⁶ probability units.
* In spin_intervals, lo and hi bound the two extrema from outside. inner_lo and inner_hi are conservative reachable endpoints for first minus second. Case is zero-based. Read exact rational widths as strings.
* In path_checks, next_lower and rival_floor favor the rival when positive. Witness columns favor the peak. The margin is positive for the certified direction. In conflicts, upper bounds the weighted mean peak advantage. The used flag means that both individually possible paths are excluded together. The 95 percent bound is redundant.
* The plots use vector PDF, 380 dpi PNG, long-format source points and metadata. The shared-function hinge plot uses 241 abscissas per setting for display. Only exact integrated areas determine a result. Historical illustrations keep their source styles and resolutions.
