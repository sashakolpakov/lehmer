# How local swaps force small parity predictions without a support lower bound

For independent fair bits $W_i$, write $Y=\sum_{i<n}W_i y^i$, $S_n=\operatorname{supp} Y$, and $m(A)=\mathbb E|\mathbb E[(-1)^{A\cdot W}\mid Y]|^2$. Fix a signed relation $Q(y)=0$ whose site support $J\subset[0,q]$ contains both endpoints; put $w=|J|$ and $D=|J-J|$. For a mask $a$ let $b_i=\sum_{j\in J} a_{i+j}\pmod2$, $0\le i<n-q$. The block estimate gives $m(A)\le(1-2^{1-w})^{\operatorname{wt}(b)/D}$. The probabilities $m(A)/|S_n|$ mix the normalized squared Walsh distributions $\pi_f(A)=|\widehat f(A)|^2/\|f\|_2^2$ of the fiber indicators, with equal weights on distinct fibers. [Block estimate (6) and the Gaussian annulus count](where-the-actual-parity-prediction-mass-of-each-endpoint-fiber-is-located.md#exponentially-small-nonlinear-predictions-whose-sum-gives-ordinary-support)

Consider any nonzero $f$ supported in one nonempty fiber. Put $H=J\cup(q+J)$ and greedily select a disjoint family of translates $i+H$ inside the word, with size
$$
 L\ge \frac{n-2q}{|H-H|},\qquad |H-H|\le 1+(2w-1)(2w-2).
$$
Suppose $n>2q$. For any real $v\ge0$ and any integer $1\le k\le L$ with $kv\le L/2$,
$$
 \Pr_{\pi_f}\{\operatorname{wt}(b)\le v\}\le 2B_k.                      \tag{1}
$$
For all odd prime fields with nonzero $y$ one can take $B_k\ll k^{-1/2}+1/p$; the same bound without $1/p$ holds in characteristic zero. For nontorsion complex powers, or powers of a multiplier in $\mathbb F_p$ with order $>2n$ and $n\le C\ln p$, one can instead take
$$
 B_k\ll_C\exp\!\left[-c_C\frac{(\ln(2+k))^{5/4}}{(\ln\ln(3+k))^{1/4}}\right],                \tag{2}
$$
with absolute constants in characteristic zero. In (1) the bound applies to every function and every endpoint at the stated mark. It uses no lower bound for $|S_n|$ or for the density of its fiber.

## Two overlapping flips

For a start $i$, flip the bits in $i+J$ and, independently, those in $i+q+J$. Their supports meet at just $i+q$. The four resulting endpoints have mixed difference
$$
 Y_{00}-Y_{01}-Y_{10}+Y_{11}=\pm 2y^{i+q}\ne0.
$$
Hence in every four-point orbit the local endpoint has maximal atom at most $3/4$. Take any $k$ starts from the disjoint family. The two flips for each start and all $2k$ flips together are independent generators on the binary cube. Averaging $f$ over the group they generate projects its Walsh transform on the masks having both $b_i=b_{i+q}=0$ at every chosen start. On each orbit, Cauchy–Schwarz bounds the squared average by its fraction of words in the given fiber times the orbit average of $|f|^2$. Under uniform orbit measure the endpoint is a fixed offset plus a sum of $k$ independent four-valued random variables. Thus the $\pi_f$-probability of all the selected syndromes being zero is at most the largest atom of any of these orbit endpoint sums. We show this is bounded by $B_k$.

Among the four outcomes in each block designate two with unequal output. Reveal whether the outcome lies in that pair, and reveal the exact outcome otherwise. The number of active blocks is binomial with parameters $k,1/2$. Conditional on the data, those blocks contribute fair binary choices of nonzero differences. For $l\ge k/4$ such choices in $\mathbb F_p$, Fourier inversion and Hölder bound the atom by
$$
 \frac1p\sum_{r\bmod p}|\cos(\pi r/p)|^l\ll p^{-1}+l^{-1/2},
$$
since multiplication of the frequency by each nonzero difference permutes the field; the sum is bounded by a Gaussian integral. In characteristic zero, take a real additive functional separating the finitely many nonzero differences, and reverse the negative steps so all are positive. A set of bit patterns producing one fixed sum is an antichain and has mass at most $2^{-l}\binom{l}{\lfloor l/2\rfloor}$. This follows by counting maximal chains. The exceptional event $l<k/4$ has probability $\exp(-\Omega(k))$, giving the first choice of $B_k$.

Choose the $k$ starts uniformly without replacement from the fixed packing of $L$. For a given mask at most $\operatorname{wt}(b)$ starts have a nonzero syndrome in their pair, because disjoint spatial blocks have disjoint check starts. If $\operatorname{wt}(b)\le v$, a union bound gives probability at least $1-kv/L\ge1/2$ of avoiding all these starts. Averaging proves (1).

## Geometric powers improve the orbit bound

For a dual character $\chi$, put $z_{ab}=\chi(Y_{ab})$ on one local four-point orbit and $\eta=(z_{00}+z_{01}+z_{10}+z_{11})/4$. Since $|z_{ab}|=1$,
$$
 1-\Re\chi(2y^{i+q})\le 16(1-|\eta|^2).
$$
Indeed $|z_{00}z_{11}-z_{10}z_{01}|^2\le2(|z_{00}-z_{10}|^2+|z_{11}-z_{01}|^2)$, and the sum of squared differences over all six pairs equals $16(1-|\eta|^2)$. Consequently on the selected starts $I$ the product of the local characteristic function moduli is at most $\exp[-k(1-G(\chi))/32]$, where $G=k^{-1}\sum_{i\in I}\Re\chi(2y^{i+q})$. The probability of any atom is bounded by the Haar integral of this product on the dual of the finitely generated additive group of the sites. This is ordinary finite Fourier inversion over a prime and Fourier integration on a torus in characteristic zero.

For each $r\ge1$, orthogonality and primitive signed-sum counts give
$$
 \int |G|^{2r}\le \exp(A_C r^5\ln(2r)) k^{-r}.                          \tag{3}
$$
Expand the real parts into signs. Every surviving $2r$-tuple has a vanishing signed sum of powers, because two is invertible over the odd prime field and the characteristic-zero group is torsion free. Decompose the labeled terms into minimal vanishing subsums, retaining repeated positions. Every block contains at least two terms. For each block of size $s$ choose one exponent in at most $k$ ways. The remaining $s-1$ terms give a nondegenerate representation of a prescribed nonzero target with boundedly many choices, at most $\exp[A_C s^5\ln(2s)]$, including repeated exponents. There are at most $r$ blocks, and the choices of partitions and signs can be absorbed in the constant. Normalization gives (3). [Prescribed-sum bound for labeled exponents, including repetitions](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

The integral on $G\le1/2$ is at most $e^{-k/64}$. The complementary Haar measure is bounded by $2^{2r}$ times (3). Take $r$ of order $(\ln k/\ln\ln k)^{1/4}$ with small enough prefactor to obtain (2).

## How much mass small nonlinear predictors carry

For bounded $w$ and $n-2q\gg n$, $L\gg_w n$ with the implied packing constant also depending on the specified lower ratio $(n-2q)/n$. Apply (1) with $v=\sqrt L$ and $k=\lfloor\sqrt L/2\rfloor$. Outside a set of $\pi_f$-mass bounded by $2B_k$, every mask has
$$
 m(A)\le (1-2^{1-w})^{\sqrt L/D}.
$$
This statement holds in every individual fiber, so it also holds for the probabilities $m(A)/|S_n|$. In the high-order logarithmic prime setting, or at the nontorsion complex marks, the exceptional mass decreases faster than every reciprocal power of $n$. It follows directly, since $0\le m(A)\le1$, that for every fixed $a>0$,
$$
 \frac{\sum_A m(A)^2}{|S_n|}\ll_{a,C,w} n^{-a}                          \tag{4}
$$
under the same width-ratio assumption, with implicit dependence on that ratio. The left side is the mean of $m(A)$ under the probabilities $m(A)/|S_n|$. More explicitly the left side is bounded by $2B_k+(1-2^{1-w})^{\sqrt L/D}$. Combining (1) with the Gaussian window theorem also allows exponential pointwise thresholds: given any fixed positive-Gaussian-mass window of share $g$ and error allowance $0<\epsilon<g$, take $k$ fixed so that $2B_k<\epsilon$, then $v=L/(2k)$. After discarding every mask with $m(A)>(1-2^{1-w})^{L/(2kD)}$, the window still carries at least $(g-\epsilon-o(1))|S_n|$ of the ordinary predictive mass. The thresholds apply without knowing how fast $|S_n|$ itself grows. Bounded weight of an available relation and sufficient room for its two translates are explicit hypotheses.
