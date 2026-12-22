# Proof that the difference field changes by at most B − ε between two points, under eight assumptions

This document gives the proof, lists every assumption it rests on, and reports the attempts to break it. Where the proof stops, it says so.

**The results it is about carry `kind = "interval-checked"`, not "proven".** What is proven is the statement of section 1, under the assumptions of section 6. The number a query returns rests on assumption A8, that the library's double-precision arithmetic stays within its allowances, and on an inverse projection of PROJ whose distance from the exact one was measured and not derived (assumption A5). So the value of `kind` says what was done, and does not call the number proven. The other value is "empirically validated". Below, a table or a result "of this kind" is one with the first value.

**Who has read it.** AI models, and no person. A first reading, by an AI model in a separate session, checked the lemmas, the proposition, the chain-rule expansion, direction and area by hand; compared `Margin.cell_ab`, `cell_rates` and the block indexing with the text; and tested `|D(q) − D(p)| ≤ B` directly on 133,992 pairs of 10 tables of this kind in 8 countries, with its own code on PROJ 9.5.1: none above, largest 0.9946 of the bound. It did not read the projection formulas or the jet arithmetic line by line. A second review, also by an AI model, had this document, `METHOD.md` and `NOTE.md` and not the code. It made 22 findings; `docs/proof/REVIEW.md` lists each one and what was done about it, and several of them changed this document. Outside this document the package calls no result and no table "proven".

## 1. What is proven, and what is not

**Statement.** Let a table be of this kind, and let the library return a bound `B` of this kind for two points `p` and `q` of the source system. Let `P` be the projection of the source system and `P⁻¹` its **exact inverse** on the area of the table. Let `C` be the coarse operation and `R` the grid operation, both **as the formulas that PROJ 9.8.1 implements, computed exactly**, except that both start with `P⁻¹`, and with the grid applied forward by bilinear interpolation of the node values as PROJ reads them from the file. Let `D = C − R` be the difference field, in metres in the target system, and `ε` the floating-point allowance of the table (`eps_fp_m`, 1e-7 m). Then, under the assumptions of section 6,

    |D(q) − D(p)| ≤ B − ε.

The distance between the two points by `C` and by `R` therefore differs by at most `B − ε`. The direction and area bounds follow from segment bounds by plane geometry (section 5).

**From the exact inverse to PROJ's.** PROJ does not compute `P⁻¹`. It computes the inverse of a projection by a truncated series or by an iteration stopped at a tolerance; call the result of those formulas `I`. Both operations start with the same step, so the field PROJ's formulas define is `D(P(I(x)))`: PROJ takes the point `x` for the point `x′ = P(I(x))`. Let `e_I` bound `|x′ − x|` over the table. Then

    |D(q′) − D(p′)| ≤ |D(q) − D(p)| + (ρ_p + ρ_q) e_I ≤ B − ε + 2 ρ_max e_I,

with `ρ_p`, `ρ_q` the rates the first and the last piece of the segment take and `ρ_max` the largest rate of the table. This uses that `p′` lies in a cell whose rate the first piece takes: a piece takes the cells within a thousandth of a cell of its box, `e_I` is far less than that (assumption A5), and a result of this kind has no edge between grids within that distance. `e_I` is **measured, not derived** (assumption A5): `docs/proof/INVERSE.md` gives it per table, with `2 ρ_max e_I`. Wherever `2 ρ_max e_I ≤ ε`, the allowance covers it and the field PROJ's formulas define obeys `≤ B`.

**Not proven:**

- **PROJ's last floating-point digits.** The proof is about the formulas. What PROJ returns differs from them by rounding, measured at up to a few nanometres. The bound carries a measured allowance of 1e-7 m for this (`eps_fp_m`), which the proof does not need and does not justify.
- **PROJ's inverse projection.** It is not the exact inverse, and how far it is from it is measured, not derived (assumption A5; `docs/proof/INVERSE.md`). For the transverse Mercator, the conic, the stereographic and the Swiss projection the measured distance is nanometres, the size of the last digit of a longitude in degrees. For the New Zealand Map Grid PROJ's inverse is good to 0.1 mm (measured: 0.07 mm), and that is not a rounding digit. PROJ takes a point given in that system, in the coarse operation and in the grid operation alike, for a point up to 0.1 mm away. To a segment this adds at most the rate times 0.1 mm at each end. At the largest rate of the New Zealand table, 115 ppm, that is 1.2e-8 m at each end and 2.3e-8 m for the segment; the allowance of 1e-7 m covers it. That allowance is the measured one of the item above, not a derived one.
- **The library's own double-precision arithmetic.** The constants of a block are interval results. What the builder does with them per cell, and what a query does with the rates, is ordinary double-precision arithmetic with allowances, not an enclosure (assumption A8).
- **The ground.** The bound is relative to the grid as PROJ applies it. The grid's own error is not in it.
- **A result whose path touches an edge between two grids of one file.** The charge at such edges is derived only in part; docs/METHOD.md lists what is not. Such a result is "empirically validated", whatever the table.
- **The opposite direction** (new system to old). Those tables are built from the coarse operation run backwards and stay "empirically validated".
- **Tables whose formulas the proof module does not have,** or where a check of this document fails. docs/VALIDATION.md gives the margin of every table, and docs/proof/RESULTS.md the reason where it is not interval-checked.

## 2. Setting

One cell of one grid, with cell coordinates `x = (ξ, η)` in the unit square. `v(x) = v₀₀ + ξ e₁ + η e₂` is the geographic position (longitude, latitude, in radians), with `e₁ = (Δλ, 0)` and `e₂ = (0, Δφ)` the sides of the cell.

- `P` is the projection of the source system, `Q` that of the target system: geographic position to metres.
- `H` is the Helmert chain of the coarse operation as a map of geographic positions: to geocentric coordinates on the source ellipsoid, the Helmert transformation, back to geographic coordinates on the target ellipsoid.
- `s(x)` is the shift of the cell's own grid: bilinear, `s = s₀₀ + ξ g₁ + η g₂ + ξη t`, from the four node values of that grid.

Then `p(x) = P(v(x))` is the source position, and

    D(x) = Q(H(v(x))) − Q(v(x) + s(x)).

**`D` is the field of the cell's own grid, on the whole closed cell.** In a file with several grids a cell can be shared: a neighbouring grid holds a strip of it, or a sub-grid covers part of it, and PROJ then applies the other grid there. Sections 2 to 4 do not ask which grid PROJ selects. They are about `D` as defined above from the cell's own four nodes, continued over the whole cell, and the builder computes every value it uses in a cell that way: `reference_of(g, …)` in `_build.py` applies `g.shift`, the bilinear field of grid `g` itself, at all nine lattice points of each cell of `g` (corners, mid-sides, centre), also at a corner where PROJ would take another grid. Where PROJ does apply another grid, a path that reaches that part pays the charge for the switch and its result is "empirically validated" (section 5).

**What the argument needs of `P`, `H` and `Q`.** On the block of a cell, enlarged as section 4 says: `P` and `H` twice and `Q` three times continuously differentiable, each given by one formula on one branch, and `DP` invertible. The formulas are compositions of elementary functions. They stop being smooth, or stop being PROJ's, in three ways, and the module refuses a block in each (`_proof.py`):

1. *A longitude difference leaves the branch.* PROJ brings the difference from the central meridian into (−π, π]; the formulas here do not wrap. For the conic, the stereographic, the Swiss projection and the New Zealand Map Grid a block is refused unless that difference stays strictly inside (−π, π) on the whole block (`_within`). The transverse Mercator is periodic in it, and PROJ takes an arctangent of two arguments where the formula here has one: a block is refused unless `cos χ cos Δλ > 0` on it (`_positive`).
2. *The Helmert chain leaves the branch.* Its two arctangents are PROJ's `atan2` only while their denominators are positive: away from the polar axis, and within a quarter turn of the longitude of the block. A block is refused otherwise (`_positive`).
3. *A function leaves its domain.* The interval logarithm and square root raise an error on an interval that reaches below zero. At zero, and for a division by an interval that contains zero, the result is an unbounded interval. In every case seen an unbounded interval ends in unbounded constants and so in a refusal; that it must, for every formula, is not shown, and belongs to what assumption A4 asks of the interval arithmetic.

A refused block gives its cells no rate, and a table with a refused block is not of this kind (`margin.blocks_failed` in the header must be 0). Checks 1 and 2 were added after the second review; before, the conditions held for every table and nothing enforced them. With them the rebuild refuses no block of this release (section 8).

`A = ∂D/∂x` and `Pₓ = ∂p/∂x` are 2 × 2 matrices. The rate at `x` is `ρ(x) = ‖A(x) Pₓ(x)⁻¹‖`, the largest singular value: how fast `D` changes per metre in the source system. A table stores, per cell, a number `ρ_k ≥ sup ρ(x)`.

## 3. The rate of a cell

For a function `F` on the cell, `B_F` is the bilinear interpolation of its four corner values. `A_B` and `P_B` are the Jacobians of `B_D` and `B_p`. Put `ρ_corner = max_c ‖A_B(c) P_B(c)⁻¹‖` over the four corners `c`, `σ` the smallest singular value of `P_B` over the four corners (the least of the four corners' smallest singular values, which is what the code takes), and `δ_B = max ‖P_B(c) P_B(c′)⁻¹ − I‖` over pairs of corners.

**Lemma 1 (corners).** For any fixed matrix `M`, `A_B(x) M` is a convex combination of its four corner values. So `‖A_B(x) M‖ ≤ max_c ‖A_B(c) M‖`, and the same for `P_B`.

*Proof.* The first column of `A_B(ξ, η)` is `(1 − η) u₀ + η u₁`, the second `(1 − ξ) w₀ + ξ w₁`, with `u`, `w` the differences along the edges. With the bilinear weights, which sum to one, `Σ w_a(ξ) w_b(η) [u_b, w_a] = A_B(ξ, η)`. A norm is convex. ∎

**Lemma 2 (gradient of the interpolation error).** Let `F` be twice continuously differentiable on the cell and `τ` any constant vector. Put `N_ξξ = sup ‖F_ξξ‖`, `N_ηη = sup ‖F_ηη‖`, `N_ξη = sup ‖F_ξη − τ‖`. Then everywhere in the cell

    ‖∂_ξ (F − B_F)‖ ≤ ½ N_ξξ + ½ N_ξη,     ‖∂_η (F − B_F)‖ ≤ ½ N_ηη + ½ N_ξη.

*Proof.* Let `L` be a bilinear function with twist `τ` and `G = F − L`. Bilinear interpolation reproduces `L`, so `F − B_F = G − B_G`, with `G_ξξ = F_ξξ`, `G_ηη = F_ηη`, `G_ξη = F_ξη − τ`. Now `∂_ξ B_G(ξ, η) = (1 − η) ∫₀¹ G_ξ(t, 0) dt + η ∫₀¹ G_ξ(t, 1) dt`, so `∂_ξ(G − B_G) = (1 − η) ∫ [G_ξ(ξ, η) − G_ξ(t, 0)] dt + η ∫ [G_ξ(ξ, η) − G_ξ(t, 1)] dt`. Going first along `η`, then along `ξ`: `‖G_ξ(ξ, η) − G_ξ(t, 0)‖ ≤ η N_ξη + |ξ − t| N_ξξ`, and `∫₀¹ |ξ − t| dt ≤ ½`. The two integrals together give at most `2 η (1 − η) N_ξη + ½ N_ξξ ≤ ½ N_ξη + ½ N_ξξ`. The same along `η`. ∎

Write `a = ½ √((N_ξξ + N_ξη)² + (N_ηη + N_ξη)²)` for `F = D` and `b` likewise for `F = p`. Then `‖A − A_B‖ ≤ a` and `‖Pₓ − P_B‖ ≤ b` in the cell.

**Proposition (the rate in a cell).** If `δ = δ_B + b/σ < 1`, then everywhere in the cell

    ρ(x) ≤ ( ρ_corner (1 + δ_B) + a/σ ) / (1 − δ).

*Proof.* Fix a corner `c₀`. By Lemma 1, `‖P_B(x) P_B(c₀)⁻¹ − I‖ ≤ δ_B`. So `Pₓ(x) P_B(c₀)⁻¹ = I + Δ` with `‖Δ‖ ≤ δ_B + b/σ = δ`, hence `Pₓ(x)⁻¹ = P_B(c₀)⁻¹ (I + Δ)⁻¹` and `‖(I + Δ)⁻¹‖ ≤ 1/(1 − δ)`. Then `ρ(x) ≤ (‖A_B(x) P_B(c₀)⁻¹‖ + a/σ)/(1 − δ)`, and by Lemma 1 again `‖A_B(x) P_B(c₀)⁻¹‖ ≤ max_c ‖A_B(c) P_B(c)⁻¹‖ ‖P_B(c) P_B(c₀)⁻¹‖ ≤ ρ_corner (1 + δ_B)`. ∎

**Corner values from PROJ.** The builder takes the corner values of `D` and `p` from PROJ, not from exact arithmetic. If each is within `ε` of the exact value (assumption A2), each edge difference is within `2ε`, and the bilinear Jacobian built from PROJ's values is within `2√2 ε` of the exact one. The Proposition holds for the Jacobians the builder actually has, with `a + 2√2 ε` and `b + 2√2 ε` in place of `a` and `b`. `ε = 2e-7 m`.

**When a cell gets a rate.** The Proposition needs every corner matrix `P_B(c)` to be invertible and `δ < 1`. The builder asks for more: `σ > 0`, and `δ ≤ ½` with every allowance already in it (the `2√2 ε` above and the factor of assumption A8 in `b`). A cell that fails gets no rate, and a path through it no bound. A finite number is not enough: with `δ > 1` the formula gives a finite negative one. The limit of one half, where the argument needs only `δ < 1`, keeps `1 − δ` away from zero, so that the division is well conditioned in double precision (A8). It was added after the second review and removes no cell of this release: the largest `δ` of any cell with a rate is 0.18 (section 8).

So everything reduces to the six numbers `N` per cell: bounds on second derivatives, in cell coordinates, of `D` (less a constant twist) and of `p`. For `p` the twist of Lemma 2 is taken as zero.

## 4. The second derivatives

Let `c(x) = H(v(x))` and `w(x) = v(x) + s(x)`, so `D = Q∘c − Q∘w`. Then `c_ξ = DH e₁`, `c_ξξ = D²H[e₁, e₁]`, `c_ξη = D²H[e₁, e₂]`; `w_ξ = e₁ + g₁ + η t`, `w_ξξ = 0`, `w_ξη = t`. The chain rule gives

    D_ξξ = (D²Q(c) − D²Q(w))[c_ξ, c_ξ] + D²Q(w)[c_ξ − w_ξ, c_ξ] + D²Q(w)[w_ξ, c_ξ − w_ξ] + DQ(c) c_ξξ,

and, with the constant `τ = −DQ(w(x₀)) t` for the centre `x₀` of the cell,

    D_ξη − τ = (D²Q(c) − D²Q(w))[c_ξ, c_η] + D²Q(w)[c_ξ − w_ξ, c_η] + D²Q(w)[w_ξ, c_η − w_η] + DQ(c) c_ξη − (DQ(w(x)) − DQ(w(x₀))) t.

Nothing in these expressions is a difference of large terms left to cancel by luck: each term is small by itself, because `c` and `w` are close (the Helmert chain and the grid describe the same datum shift) and so are their derivatives.

**Constants of a block.** Cells are gathered in blocks of about a quarter of a degree. For each block, interval arithmetic (section 4.1) gives numbers valid on the whole block:

| Constant | Meaning |
|---|---|
| `M₁`, `M₂`, `M₃` | `sup ‖DQ‖`, `‖D²Q‖`, `‖D³Q‖` over the block, enlarged by as far as `H` or the shift can move a point |
| `M₂ᴾ` | `sup ‖D²P‖` over the block |
| `m_P` | a lower bound on the smallest stretch of `P` |
| `κ₁`, `κ₂` | `sup ‖DH − I‖`, `sup ‖D²H‖` over the block |
| `h_c`, `J_c` | `H(v) − v` and `DH − I` at the centre of the block, with their (tiny) intervals |
| `R` | half the diagonal of the block |

**Quantities of a cell,** from its four node values and the block: `G₁`, `G₂` the largest change of the shift along a ξ-edge and along an η-edge; `T = |t|` the twist; and

    d   = max over corners |h_c − s_corner| + κ₁ R        ≥ |c − w|          (how far apart the two arguments of Q are)
    Δ₁  = max over the two ξ-edges |J_c e₁ − g₁| + κ₂ R |e₁|   ≥ |c_ξ − w_ξ|
    Δ₂  likewise along η.

These use that `s(x)` is a convex combination of the corner values and `g₁ + η t` of the two edge differences, and that `H − id` and `DH − I` change over the block by at most `κ₁ R` and `κ₂ R`. The maxima with `h_c` and `J_c` are taken over every value their intervals allow: the radius of each interval is added (`hc_rad`, `jc_rad` in the code).

The bounds need numbers that hold at every point of the cell, not derivatives at one point. Put

    C₁ = (1 + κ₁)|e₁|,   C₂ = (1 + κ₁)|e₂|        so that  |c_ξ| ≤ C₁,  |c_η| ≤ C₂  everywhere in the cell,
    W₁ = |e₁| + G₁,       W₂ = |e₂| + G₂           so that  |w_ξ| ≤ W₁,  |w_η| ≤ W₂  everywhere in the cell,

and note `|w(x) − w(x₀)| ≤ ½(W₁ + W₂)` for the centre `x₀`, since `x − x₀` has components of at most one half. Then

    N_ξξ ≤ M₃ d C₁² + M₂ Δ₁ (C₁ + W₁) + M₁ κ₂ |e₁|²
    N_ηη ≤ M₃ d C₂² + M₂ Δ₂ (C₂ + W₂) + M₁ κ₂ |e₂|²
    N_ξη ≤ M₃ d C₁ C₂ + M₂ (Δ₁ C₂ + W₁ Δ₂) + M₁ κ₂ |e₁||e₂| + M₂ · ½(W₁ + W₂) · T

and for the position, `N_ξξ ≤ M₂ᴾ |e₁|²`, `N_ηη ≤ M₂ᴾ |e₂|²`, `N_ξη ≤ M₂ᴾ |e₁||e₂|`. The mean value theorem is used on straight lines between `c` and `w`; both lie in the enlarged block, which is convex, and on which `Q` is three times continuously differentiable on one branch (section 2). These are the formulas in `gridbound/_proof.py`, `Margin.cell_ab`, where `C` and `W` are `c1`, `c2`, `w1`, `w2`. An earlier version of this section wrote `|c_ξ|` and `|w_ξ|` where it meant these uniform numbers; the code always used them, and no number changed.

### 4.1 The constants, by interval arithmetic

A function of longitude and latitude is carried as a **Taylor jet**: its partial derivatives up to third order. Each coefficient is an **interval**, and every operation rounds outwards, so that if the two variables are intervals covering a block, each coefficient encloses the corresponding derivative at every point of the block. Sums, products, quotients, square root, exponential, logarithm, sine, cosine, arctangent and their compositions are done on jets by the chain rule. The norm of a tensor of derivatives is bounded by its Frobenius norm, which bounds the operator norm: the root of the sum, over every ordering of the indices, of the squares of the largest absolute values of the interval entries. For an entry `[l, u]` that is `max(|l|, |u|)`, not `u`. A jet stores normalised Taylor coefficients, one for each distinct partial derivative: the coefficient of order `(i, j)` is multiplied by `i! j!` to give the derivative and its square is counted `(i + j)! / (i! j!)` times, once for each ordering (`_sup` and `norms` in `_proof.py`). For a second derivative that is `f₁₁² + 2 f₁₂² + f₂₂²`. An earlier version of this sentence said "the upper ends"; the code always took absolute values and multiplicities. The lower bound `m_P` on the smallest stretch is the smallest singular value of the matrix of interval midpoints less the Frobenius norm of the half-widths; the stretch `‖DQ‖` by the largest singular value of the matrix of interval midpoints plus the Frobenius norm of the half-widths. The arithmetic is mpmath's interval context at 40 digits.

**Where the intervals end.** The constants of a block are upper ends of intervals, rounded outwards. What is done with them per cell is not interval arithmetic. The combination of a block's constants with the node values of a cell into `a` and `b` (`Margin.cell_ab`), and of `a` and `b` with the corner Jacobians into the rate (`cell_rates`), are computed in double precision, and each result is multiplied by 1 + 1e-9: a relative allowance in place of outward rounding. The rounding of those few operations is of the order of 1e-16 each, far below the allowance unless `1 − δ` is itself very small; it is an allowance and not an enclosure.

**The formulas** are written out from PROJ 9.8.1:

| Method | PROJ source | What is implemented |
|---|---|---|
| Lambert conic conformal, one or two standard parallels | `lcc.cpp`, `tsfn.cpp`, `msfn.cpp` | the forward formula with `n`, `c`, `ρ₀` as PROJ sets them up |
| Transverse Mercator, UTM | `tmerc.cpp` (the default, Poder and Engsager), `latitudes.cpp` | conformal latitude and the rectifying series to sixth order in the third flattening, PROJ's coefficients as exact fractions |
| Oblique stereographic | `sterea.cpp`, `gauss.cpp` | the Gauss sphere and the stereographic projection on it |
| Swiss oblique Mercator | `somerc.cpp` | forward formula |
| New Zealand Map Grid | `nzmg.cpp`, `zpoly1.cpp` | the two polynomials, PROJ's coefficients |
| Geographic to geocentric and back | `cart.cpp` | forward; back by Bowring's formula, as PROJ does, not iterated |
| Helmert, three or seven parameters | `helmert.cpp` | PROJ's default small-angle rotation matrix, both conventions |

A step with any parameter the module does not know (an exact rotation matrix, rates in time, a pivot point, other units) makes the method "not available", and the table is not of this kind.

**The Helmert chain** needs care: `H` is almost the identity, and `H − id` computed as a difference of two large interval expressions would have intervals wider than the result. Instead the chain is switched on by a parameter `t` from 0 to 1: the Helmert transformation becomes `X + t (A X + T − X)`, and the target ellipsoid's semi-major axis and flattening move linearly from the source ellipsoid's to the target's. At `t = 1` this is PROJ's chain. At `t = 0` it is Bowring's formula applied to a point of the very ellipsoid it lies on, where the formula is exact: the identity. (With `p = a cos β`, `z = b sin β` the formula gives `tan φ = b sin β (1 + e′² sin² β) / (a cos β (1 − e² cos² β))`, and `b² (1 + e′² sin² β) = a² (1 − e² cos² β)`, so `tan φ = (a/b) tan β`.) Therefore `H − id = ∫₀¹ ∂H/∂t dt`, and bounds on `∂H/∂t` and its derivatives in longitude and latitude over the block and over `t` in [0, 1] bound `H − id`, `DH − I` and `D²H`. The derivative in `t` is small term by term. Jets carry `t` as a third variable to first order: the entries used are `(i, j, 1)` with `i + j ≤ 2`, the derivative in `t` of `H` and of its first and second derivatives in longitude and latitude. They have total order three at most, which is what the composition rules of a jet enclose; the entries with `i + j = 3` and a `t` are not used and would not be valid.

What this needs, said in full:

- *Height zero.* The chain takes a point of the source ellipsoid. PROJ's pipeline pushes the third coordinate before the geocentric step and pops it after; a horizontal transformation enters with height zero. Assumption A6 means this by "two dimensions".
- *Both components at `t = 0`.* For the latitude the identity is the computation above. For the longitude, at `t = 0` the Cartesian `X` and `Y` are unchanged, and the arctangent, taken around the longitude of the block, returns the longitude it started from. Equal tangents alone would not settle the branch; the quarter turn does.
- *One branch, no singularity, over the whole block and all `t` in [0, 1].* Checked for each block (section 2, point 2): the denominators of both arctangents are positive, which also keeps the point off the polar axis. The semi-major axis and the flattening move on a straight line between those of the two ellipsoids, so every ellipsoid in between is a valid one.
- *Differentiating under the integral.* `H` and the derivatives listed are compositions of elementary functions inside their domains on the block times [0, 1], hence continuous there.

## 5. From the rate of a cell to a result

**A segment.** The segment from `p` to `q` is straight in the source system. It is cut into pieces of at most one eighth of the shortest cell side of the table. Inside one grid `D` is continuous, and differentiable inside each cell with `‖dD/ds‖ ≤ ρ_k` along the path. So `|D(q) − D(p)| ≤ Σ (largest rate of the cells a piece meets) × (length of the piece)`.

Why the sum may be taken, in full. Each cell has its own field, continuously differentiable on its closed square (section 2). Two neighbouring cells of one grid share a side and the two nodes on it, and a bilinear field is linear along a side, so their fields agree on the shared side. A grid has finitely many cells. So along a straight path that stays on one grid, `D` is continuous and piecewise continuously differentiable with finitely many pieces: it is Lipschitz, and `|D(q) − D(p)| ≤ ∫ ‖dD/ds‖ ds`. Where the path crosses a side or touches a corner in a point, that point has no length. Where it runs along a side, the derivative along the side is the same from both cells and at most the rate of either; a piece on a side takes both. This needs three things of the path, and the lookup gives no bound without them: it stays in the table; every cell its pieces take has a rate; and it stays on one grid. A path that comes within a thousandth of a cell of a side of its grid pays the charge of that side, and its result is then not of this kind (docs/METHOD.md).

Which cells a piece meets is decided from the geographic positions of its two ends: every cell that the box spanned by the two ends touches, widened by a thousandth of a cell. That is the whole rectangle, not only the two cells of the ends: a short piece across a corner passes through a third cell, whose rate can be the largest. If the box reaches over more than two cells in a direction, there is no bound (`_Grid.cell_rate` in `_table.py`). The piece is straight in the projected plane and slightly curved in geographic coordinates. It leaves the box of its ends by at most `L²/8 × sup ‖D²(P⁻¹)‖`, and `‖D²(P⁻¹)‖ ≤ M₂ᴾ / m_P³`. The builder checks, for each table of this kind, that this is at most half the widening (`margin.piece_bulge_rad` against `margin.piece_bulge_allowed_rad` in the header); the other half is left for the accuracy of PROJ's inverse projection (assumption A5). A table that fails this check is not of this kind.

**The outer edge.** A piece that comes within the widened band of a side of the grid with no grid beyond gets no bound. So every piece with a bound lies where the grid is interpolated bilinearly, as section 2 assumes.

**Rounding of the table.** Rates are stored rounded up, in steps of 6%. The block variant stores the largest rate of each block.

**Direction and area: which vectors.** Both are about what PROJ's two operations give, so `c`, `r` and `D` here are taken at the points PROJ takes the query points for (section 1). For those, the change of `D` over a segment is at most `B₁ = B − ε + 2 ρ_max e_I`. Write `ε₁ = B − B₁ = ε − 2 ρ_max e_I` for what is left of the allowance: at least 0.84 ε in this release (`docs/proof/INVERSE.md`).

**Direction.** The coarse operation puts the two points at `c_a` and `c_b`, the grid operation at `c − D`. The grid's vector differs from the coarse vector by `D(b) − D(a)`, of length at most `B₁`. Let `L = |c_b − c_a|`. If `B₁ < L`, the grid's vector lies in a disc of radius `B₁` around the coarse vector that does not hold the origin, and the angle between the two is at most `asin(B₁ / L)`, reached by a tangent to the disc. If `B₁ ≥ L`, π bounds the angle between any two vectors that are not zero; it says nothing if the grid's vector is zero, which has no direction. If the coarse vector is zero, or the two points coincide, the library gives no bound (`POINTS_COINCIDE`).

The library computes `asin(B / L̂)`, with `L̂` the length from PROJ's coarse positions, and returns π unless `B < L̂`. This is at least the angle above whenever `|L̂ − L| ≤ ε₁`: then `B < L̂` gives `B₁ < L`, and `(B₁ + ε₁) / (L + ε₁) ≥ B₁ / L`. That PROJ's coarse positions are that good is part of assumption A8. An earlier version of this paragraph gave a condition with a factor of 50; it was not derived and is withdrawn. No number changed.

**Area.** For a polygon with vertices `i` in order, let `S` be its signed area by the shoelace formula, `c_i` the vertex as the coarse operation gives it, `r_i` as the grid operation gives it, and `e_i = (c_i − r_i) − (c_a − r_a)` the move of vertex `i` relative to an anchor vertex `a`. Moving all vertices by the same vector does not change `S`, so

    S(c) − S(r) = ½ Σ e_i × (c_{i+1} − c_{i−1}) − ½ Σ e_i × e_{i+1},

an identity for signed areas, with the same vertices in the same order on both sides. Hence `|S(c) − S(r)| ≤ ½ Σ β_i |c_{i+1} − c_{i−1}| + ½ Σ β_i β_{i+1}` for any `β_i ≥ |e_i|`, with `β_a = 0`; the segment bound `B₁` from the anchor to vertex `i` is such a number. What the library calls the area of a polygon is `|S|`, and `||S(c)| − |S(r)|| ≤ |S(c) − S(r)|`, so the bound holds for it. For a polygon that crosses itself `|S|` is not the area of the region covered; the bound is about `|S|`. The bound needs a segment bound from the anchor to **every** vertex: if one of those segments has none, the polygon has none, whatever its sides.

The library uses `b_i = B` of that segment, which is `β_i + ε₁` or more, and the chords `|c_{i+1} − c_{i−1}|` from PROJ's coarse positions. With chords good to `ε₁` (assumption A8) its number is at least the bound above for every polygon whose chords add up to more than `ε₁`: each product `b_i b_{i+1}` exceeds `β_i β_{i+1}` by at least `ε₁ (β_i + β_{i+1})`, every vertex but the anchor is in at least one such product, and that outweighs what chords short by `ε₁` lose. How the two areas themselves are computed is not the library's affair, and a careless sum loses more than the bound (docs/METHOD.md).

## 6. Assumptions

Each is stated with what checks it. None of the checks is a proof.

- **A1. The formulas are PROJ's.** The module was written from PROJ's source by hand. Checked: at the nodes of A2; and by differences of PROJ's own results against the derivatives of the formulas (section 7, check 2). Not a formal verification of PROJ's code.
- **A2. PROJ at the lattice nodes.** What the builder takes from PROJ at a node of the lattice (the source position, and the difference field of the cell's own grid, section 2) is within 2e-7 m of the exact value of the formulas, as a distance in the plane. Checked per table at 64 or more nodes of validated cells (fewer only where the table has fewer), in 40-digit arithmetic; a table is not of this kind if the largest difference exceeds a quarter of the allowance. Largest seen in this release: see section 8.
- **A3. The grid as read.** The node values the proof uses are those PROJ interpolates. Checked per build: the grid operation computed from this library's own reading of the file against PROJ's, at 20,000 random points (refused above 1e-6 m; seen: a few nanometres), and which grid PROJ applies where, at the same points.
- **A4. The interval arithmetic.** mpmath's interval context rounds outwards for the four operations, square root, exponential, logarithm, sine and cosine. Arctangent is computed with ten guard digits and widened by far more than its error. mpmath is not formally verified. The intervals cover the constants of a block only; the per-cell combination is double precision with a relative allowance of 1e-9 (section 4.1).
- **A5. PROJ's inverse projection** is one smooth branch over the table, and `P(I(x))` is within `e_I` of `x` (section 1). It is used twice: to find the cells of a point, where half a thousandth of a cell is asked of it, centimetres at the least; and in passing from the exact inverse to PROJ's, where `2 ρ_max e_I` has to stay within the allowance `ε`. Measured per table, at about 400 points of the validated cells, in 40-digit arithmetic (`tools/inverse_check.py`, `docs/proof/INVERSE.md`): the largest distance is 6.9e-5 m for the New Zealand Map Grid (1 table), 2e-8 m for the conic projection (6 tables), and between 2e-9 and 7e-9 m for the transverse Mercator and UTM (128 tables), the stereographic (1) and the Swiss projection (1). The most it adds to a segment is 1.6e-8 m, for New Zealand, 16% of the allowance; for every other table it is 2e-11 m or less. A measurement at points is not a bound over the area, and PROJ's inverse algorithms were not analysed. That a straight piece stays, in geographic coordinates, where the curvature bound of section 5 holds is taken from the largest `M₂ᴾ / m_P³` over all blocks of the table, so nothing circular enters; that `P⁻¹` is a single branch along the piece is assumed here, not derived.
- **A6. Bilinear, forward, two dimensions.** The reference operation is: inverse projection, `hgridshift` forward on a file whose grids are interpolated bilinearly, projection. The builder refuses anything else.
- **A7. The same PROJ, the same grid file** (by hash), the same coarse operation parameters as in the table's header.
- **A8. The library's double-precision arithmetic.** Only the constants of a block are enclosed by intervals. Three computations are ordinary double-precision arithmetic, rounded to nearest, with allowances in place of outward rounding:
  - *the block constants, once they leave the intervals:* each upper end is turned into a double and raised by 1e-14 of itself, and the norms are sums and roots of doubles, raised by 1e-12;
  - *the cell:* the differences of the corner values, the corner matrices and their inverses, `σ`, `δ_B`, the combination into `a` and `b` (`Margin.cell_ab`) and into the rate (`cell_rates`). `a`, `b` and the rate are each raised by 1e-9 of themselves. The rate is then stored at the next step of 6% above it, found by a logarithm with a tolerance: a rate that exceeds a step by less than 6e-14 of itself keeps that step (`quantise` in `_table.py`), which the 1e-9 outweighs;
  - *the query:* the cutting of the segment, PROJ's inverse for the lookup, the sum of rate times length, and PROJ's coarse positions for directions and areas, which have to be good to 4e-8 m each, so that a length or a chord is good to `ε₁` (section 5).

  The assumption is that the allowances are larger than the rounding they stand for. What speaks for it: the operations are few, and each rounds by about 1e-16 of its result; the one place where such an error grows is a division by `1 − δ`, and the builder refuses a cell unless `δ ≤ ½` (section 3), with the largest `δ` of this release at 0.18; PROJ against the formulas at the checked nodes is within 2.0e-8 m (A2). What it does not have: a forward error analysis. The rounding of rates upwards in steps of 6% is not such a safeguard either. A rate just below a step is stored at that step and gains nothing from it; a rate whose true value lies just above a step and whose computed value just below would be stored one step too low, and only the allowance of 1e-9 stands against that. Every result of this kind rests on A8 as on the others.

## 7. Trying to break it

`tools/break_proof.py` attacks a table of this kind. Nothing in it is part of the proof: each check compares a number the proof claims is an upper bound with a value measured in the place where the bound has least room. A value above 1 would be a counter-example.

1. **Constants of blocks.** In the blocks of 60 cells among those below, the derivatives of the formulas at the corners and at random points of the block (exact, at a point) against the block's constants; also `H − id` and `DH − I` against the centre values plus `κ R`.
2. **The formulas against PROJ.** Second and third differences of PROJ's own projections over 0.02 degrees against the derivatives of the formulas at the same points.
3. **Cells.** For each grid of the table that has validated cells: the 100 cells with the largest rate, 100 random ones, and the 100 with the largest interval-checked `a` among 1,200 sampled; duplicates count once, and a grid with fewer cells gives fewer. A table on a file with one grid has at most 300 such cells; a table on a file with twenty grids can have several thousand (the largest has 7,756). A 17 × 17 lattice through PROJ in each. Second differences of `D` and `p` against the `N` of section 4; the gradient of the interpolation remainder against `a` and `b`; the local rate against the rate of the table. In a file with several grids a cell can be shared: a neighbouring grid holds a strip of it, or a sub-grid covers part of it. The claim of section 3 is the rate of a cell where the cell's own grid is the one PROJ applies. In a shared cell only the local rate is measured, on lattice squares whose four corners lie on the own grid; the second differences and the remainder, whose stencils would mix two grids, are not. What the same measure reads across the line where the grid changes is reported apart, as information: the field jumps there, the proof claims nothing, and the table charges the jump (section 5).
4. **Pairs.** About 20,000 short pairs with both ends in those cells or reaching into their neighbours, against the bound the table gives.

Besides this, every table passes the validation of docs/VALIDATION.md: random pairs, directions and polygons, the pointwise check, and the targeted tests at structural boundaries.

## 8. Results

See the end of docs/VALIDATION.md and `docs/proof/` for the numbers of this release: which tables are of this kind, the node check of each, how much the interval-checked margin raises the rates over the estimated one, and the output of the attempts to break the proof.

In short, for release 0.2 (`docs/proof/RESULTS.md`, 22 December 2026):

- **137 full tables of the forward direction have an interval-checked margin,** and their block tables with them: 222 of the 369 tables the rebuild makes. 96 full tables do not: 75 for the opposite direction, 16 where a piece of a path can bulge out of the cells it is given (high latitudes of the Canadian national grid), 5 whose coarse operation is not of the form the proof module has (NAD83 to WGS 84 (1)).
- **The cost.** Against the estimated margin of release 0.1, the sum of the rates of a table rises by 0.00% to 13.67%, in the median by 1.21%.
- **The node check of assumption A2.** Largest difference between PROJ and the formulas at a checked node: 2.0e-8 m, against an allowance of 2e-7 m.
- **Trying to break it.** 69,721 cells and 2,566,143 short pairs on the 137 tables. No value above its bound; the largest is 0.99996 (a derivative at a point against the constant of its block). 447 of the cells are shared with another grid and were measured on their own part only, as section 7 says. A first version of check 3 did not make that distinction and reported eight tables as broken; the fault was in the check.
- **The limit on `δ`** (section 3). Over the 158 forward operations the rebuild scans, the largest `δ` of a cell with a rate is 0.178, in the Canadian national grid in UTM zone 19; the median of the largest per operation is 0.016. The limit of one half leaves no cell of any table without a rate. In one scan that leads to no table (Austria, the opposite direction) 1,963 cells lie between one half and one.
- **Branches** (section 2). 411,087 blocks on the 137 tables; none refused.
- **PROJ's inverse** (assumption A5, `docs/proof/INVERSE.md`). At about 400 points per table the largest distance from the exact inverse is 6.9e-5 m for the New Zealand Map Grid and 2e-8 m or less for every other method; the most it adds to a segment is 1.6e-8 m (New Zealand), 16% of the allowance.
- **The rebuild after the second review** (22 December 2026), with the limit on `δ`, the branch checks and one more targeted test: the packed rates of all 369 tables are byte for byte what they were. 232 files are identical; the 137 on files with corners between grids have one more record in their header, that of the test in the square beyond a corner (`corner_slivers`: 1,370,000 pairs, 305,079 with a bound, none above, largest truth over bound 0.964).
