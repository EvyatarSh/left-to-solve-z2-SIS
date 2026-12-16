# A lower bound of 99/250 for the contact process on the square lattice

The recovery rate is one. Each oriented nearest-neighbour edge transmits at rate
$\lambda$. The bound is for this per-neighbour convention.

## Replay

Run `python run.py` from this directory with Python 3.12. The replay uses the Python standard library and NumPy. The first line gives the finite window, counts and exact
integer check. The last line gives the enclosure in the requested JSON format.
The script includes a compressed seed for its multipliers and reconstructs
them before verification. It needs neither a network nor an external data file. The optional flag `--dual` prints the expanded integer
dual as JSON lines before the summary. This produces a large text stream.
The optional flag `--weights` exports the reconstructed integer multipliers for an independent audit.

## From stationarity to a finite problem

Let $\nu$ be the upper invariant law, obtained by starting with every site
occupied. The graphical construction gives its translation and square symmetry
invariance. It dominates every other invariant law by attractiveness. Indeed,
the process from any invariant law is dominated by the process started full at
each time. Take the limit on increasing cylinder events. So it suffices to
show that $\rho=\nu(\eta(0)=1)=0$. Then all sites are empty almost surely,
and the same holds under every invariant law.

For a finite set $A$, write $u(A)=\nu(\eta\cap A\ne\varnothing)$, identifying a
configuration with its occupied sites. In particular $u(\varnothing)=0$.
Use one variable per orbit under translation, reflection and rotation by
multiples of 90 degrees. For every nonempty set we have
$\rho\le u(A)\le |A|\rho$ by inclusion and the union bound.

Write $A-i=A\setminus\{i\}$ and $A+b=A\cup\{b\}$. At $p/q=99/250$, stationarity
of the hit indicator gives the integer row

$$
G_A=q\sum_{i\in A}[u(A-i)-u(A)]
 +p\sum_{i\in A}\sum_{b\sim i,\ b\notin A}[u(A+b)-u(A)]=0.
$$

A recovery affects the indicator exactly when the recovering site was the
only occupied site of $A$. An incoming arrow affects it when $A$ was vacant
and the exterior endpoint occupied. Thus the sum counts edges, even when two
or more arrows have the same exterior endpoint. It is legitimate to apply the
generator because the hit indicator is a bounded local function with only
finitely many relevant clocks.

For distinct $i,j$ in $B$, the two rows

$$
M_{B,i}=u(B)-u(B-i)\ge0,
\qquad
P_{B,i,j}=u(B-i)+u(B-j)-u(B-i-j)-u(B)\ge0
$$

are probabilities. They are the events that the occupied sites of $B$ are
exactly $\{i\}$ and exactly $\{i,j\}$, respectively. In particular, applying
a P row keeps the overlap term with a minus sign.

The finite LP can be read as maximizing $\rho$ over normalized, nonnegative
cylinder probabilities on $\{0,\ldots,10\}^2$, with orbit equalities for
the hit probabilities and the G rows listed by the program. Every set used
fits there after translation. Different generator terms can be translated
separately because they are expectations. No periodic boundary is imposed.
One can equivalently use the weaker LP consisting only of the displayed
hit-probability constraints, $0\le\rho\le1$, $u(\varnothing)=0$ and
$u(\{0\})=\rho$. All the inequalities used are explicit nonnegative sums
of cylinder probabilities. The all-empty law attains zero.

## The exact dual

Start with $\sum_A w_A G_A=0$. The weights $w_A$ are signed integers since
the generator rows are equalities. Maintain its coefficient dictionary R.
For each exterior set B, meaning an orbit without a generator weight, remove
its coefficient $z$ in decreasing order of cardinality.

* If $z<0$, add $(-z)M_{B,i}$. This replaces $z u(B)$ by $z u(B-i)$.
* If $z>0$, add P rows with nonnegative integer coefficients totalling $z$.
  For each coefficient $t$ this replaces $t u(B)$ by
  $t[u(B-i)+u(B-j)-u(B-i-j)]$.
* If $z=0$, simply remove the entry.

Each replacement increases the expression weakly, so the result is
nonnegative. The procedure always passes terms to smaller sets. The program
checks all required subset lookups. With final coefficients $r_A$, put
$L=\sum_{r_A<0}r_A$ and $U=\sum_{r_A>0}|A|r_A$. Then

$$
0\le\sum_A r_A u(A)\le (L+U)\rho.
$$

The program reports the two sums and their sum `gamma`. It raises an error
unless `gamma` is strictly negative. For a successful replay, set
$C=-(L+U)>0$. Adding the appropriate multiples of the lower and upper
box constraints yields the nonnegative expression $-C\rho$. Dividing by
$C$ gives a rational dual certificate of $\rho\le0$. Monotonicity in
the rate gives $\lambda_c(\mathbb Z^2)\ge99/250$.

There is also a direct survival interpretation. In the common graphical
construction, take $u(A)$ to be the probability of survival from A.
Additivity and finiteness of A make it the union probability of survival
from its singleton seeds. The same G rows follow by conditioning on the
first state change. All the inequalities therefore apply unchanged.

## Encoding and error analysis

A point $(x,y)$ is bit $11x+y$ in a nonnegative integer mask. Shift the
minimum of each coordinate to zero and minimize the mask over the eight
square symmetries. The embedded Base85 / XZ block stores a sequence of positive little-endian
64-bit mask differences followed by signed 32-bit approximations to the
generator multipliers. NumPy performs 24 deterministic residual corrections
to propose a higher-precision vector and rounds it to signed integers.
The search output can vary with numerical arithmetic. Every replay rebuilds
the certificate from those integers, checks the choices of positivity rows,
and checks the strict sign with unbounded Python integers. A bad proposal
fails to certify an interval. The certified conclusion is independent of any
floating-point error bound.

For the expanded stream, site indices start at zero in order of increasing
set-bit position. A G record gives mask and signed multiplier. An M record
gives mask, one site index and multiplier. A P record gives mask, two indices
and multiplier. L and U records give mask and multiplier for the respective
lower and upper box inequalities above. The window, rate and verification
statistics follow. In default mode the dual is encoded by the reconstructed weights
and the deterministic expansion rules. Exporting it is optional.

The choice of pairs, tie breaking and the numerical procedure that proposed
the multipliers do not enter the soundness argument. In particular the
integer division with remainder in the tie rule preserves the exact sum.
All rounding used to create the weights is covered by the residual L and U.
The upper endpoint 2 follows separately by restricting to a coordinate line
and using the classical one-dimensional upper bound of Holley and Liggett.

## References and prior work

* R. Durrett, [Two Fundamental Models](https://sites.math.duke.edu/~rtd/PASTA/IPSch2.pdf), for the graphical construction and upper invariant law.
* R. Holley and T. Liggett, [The Survival of Contact Processes](https://doi.org/10.1214/aop/1176995567), Ann. Probab. 6 (1978), 198–206.
* [Cho, arXiv:2505.13609](https://arxiv.org/abs/2505.13609), for the invariant-measure LP approach.
* The descriptions of [contribution 108](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/108) and [contribution 194](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/194) motivated the hit-probability coordinates, residual bound and connected shape families. The present search and verifiers were written separately.
* [Problem and verification contract](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound).


## Scope and Lean formalization

This is an independent certificate at 0.396. The stronger bounds in
[#330](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/330)
and [#369](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/369)
are relevant comparisons. The claimed lower endpoint clears the problem's
stated 0.362 target. The exact critical rate remains open.

The original, larger certificate for this same lower bound was also checked
in a separate Lean 4.19 formalization of finite-seed extinction and the
continuous-time threshold. Its theorem is `Contact.square_lattice_bound`.
The large computation in that formalization uses `native_decide`, which
adds `Lean.ofReduceBool` to its axiom report. The certified-computation
submission is checked by the integer replay described above.
