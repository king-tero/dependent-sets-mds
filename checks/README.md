# Finite checks

Run `python3 -IB verify.py` from the parent directory with Python 3.10 or later. The programs use only the standard library. Explicit checks stay active under optimization.

## Small inversive planes

`circles.py` constructs (1,x,y,x²+xy+cy²) together with (0,0,0,1), choosing c so the binary quadratic form is anisotropic. For q=4 and q=8 it uses X²+X+1 and X³+X+1. Other orders are prime. It lists every circle and checks that each triple occurs exactly once.

Affine points have indices x+qy, with q² for infinity. After fixing the triple 0,1,∞, the search extends it in increasing order of the remaining indices, excluding all remaining points of each circle through three selected points. The projective group acts transitively on ordered triples in this model. Each entry in `through_fixed_triple` counts sets containing a fixed triple. The enumeration is exhaustive only for the listed fields.

## The quadratic graph

`layers.py` uses F9 and F16 with subfields of orders 3 and 4. It chooses explicit permutations of the nonzero labels at each direction of two layers. It compares the enumeration of all four-row sets against the plane count over all column pairs. The affine cases omit the row direction at infinity and model the missing columns at infinity by deleting all their edges. Additional tests remove individual incidences irregularly. The program checks the pencil inequality, the projective first moment without deletions, the charge per deletion and the equality between the summed companion count and four times the number of copies. It does not exhaust the permutations.

## Singular minors and odd lines

`minors.py` works with prime fields and with the polynomial models defined by X²+X+1, X³+X+1 and X²+1 in orders 4, 8 and 9 respectively. For 27 choices of field and dimension, Gaussian elimination on each maximal square submatrix of a tangent extension is compared with direct subset counts for every parameter. The program verifies the two-column example in dimension three for the orders congruent to 2 modulo 3 that it tests.

For twelve choices of field and dimension, the script enumerates the exterior points of the standard curve. It computes each cost by testing binary forms with distinct roots and, separately, counts the prefixes killed identically or completed by a repeated root. With unordered prefixes, the identity tested is dM = binom(q+1,d−1) + qZ − R, where R is summed over the possible repeated roots in each prefix. The script checks the exceptional degree-four case in characteristic three. The small-field distribution is a measurement, not an assertion that every asymptotic equality case holds at these orders.

The last four lines concern odd intersections in prime planes. A set of q+2 or more points contains a projective frame unless all but one point are on a line. Indeed, choose a triangle. Any point off the three sides completes the frame, as do interior points on two sides together with the two vertices other than their shared vertex. A projectivity takes a frame to the three unit points and (1,1,1). Enumerate all remaining choices after that normalization. The exceptional case of a full line and one additional point has q²−1 odd secants. Only q = 3, 5, 7 with a = 1 and q = 5 with a = 2 are enumerated here.

None of these checks is used as a proof of a general theorem.
