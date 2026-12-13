# What the largest expanding conjugates force in one cosine tail

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)$. On the character torus of $\mathbb Z[\alpha]$, with Haar probability, write $C_N=N^{-1}\sum_{j<N}\cos(2\pi\chi(\alpha^j))$, where $\chi$ has values in $\mathbb R/\mathbb Z$. Let $P_\alpha(t)=\lim_{N\to\infty} N^{-1}\ln\mathbb E e^{tNC_N}$, and let $I_\alpha(s)$ be the limiting upper-tail rate for $C_N\ge s$, $0<s<1$. The pressure is the convex dual of the rate on positive tilts. The mixture of Haar and the fixed point gives $I_\alpha(s)\le sH$. [Native pressure, upper-tail rate and prime transfer](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)

For fixed $0<\delta<1$, put $h_i=\ln|\alpha_i|$ at expanding conjugates, counting conjugate pairs twice, and set
```math
 H_\delta=\sum_{h_i\ge\delta H}h_i.
```
Along any family with $H\to0$ and $H_\delta>0$,
```math
 P_\alpha(H_\delta)=o_\delta(H_\delta),\qquad
 I_\alpha(s)\ge sH_\delta-o_\delta(H).
 \tag{1}
```
In particular $I_\alpha(s)/H\to s$ whenever a bounded number of expanding conjugates carries all but $o(H)$ of the measure, or more generally when $\lim_{\delta\downarrow0}\liminf H_\delta/H=1$. Conversely any fixed shortfall $I_\alpha(s)/H\le s-\eta$ requires at least $(\eta/s-o_\delta(1))H$ outside *every* fixed relative size cutoff. On the same families with full limiting measure in these conjugates, $P_\alpha(uH)/H\to(u-1)_+$ uniformly for $u\ge0$ in absolute error. Indeed $P_\alpha$ is nondecreasing on positive tilts by convexity and its zero derivative at zero for each finite moment; alternatively use the positive Fourier expansion for nonnegative tilts. It is $1$-Lipschitz, and $P_\alpha(t)\ge\max(0,t-H)$. Apply (1) and then let $\delta$ decrease. The source family is hypothetical when its Mahler measures tend to one. The argument extends the [one expanding real conjugate calculation](sparse-signed-returns-at-a-near-one-salem-number.md).

## Several positive real readings

First take a conjugation-invariant list of $r$ distinct expanding conjugates of a unit $\beta$. In this section they are positive real. Write $h>0$ for the sum of their logarithms and $l_i=(\ln\beta_i)/h$, with $l_i\ge\delta>0$ and $\sum l_i=1$. In the limit $h\to0$, let independent ternary digits have masses $1-h,h/2,h/2$ at $0,+1,-1$. A native return implies return in all the real coordinates. Reverse the word and multiply each reading by a nonzero constant, so the weight at position $j$ in coordinate $i$ is $e^{-l_i h j}$.

Choose a block with scaled length $D=h B\to\infty$, with $D=o(\ln(1/h))$. Within it use bins of length $\lfloor\theta/h\rfloor$ sites where $\theta=D^{-1/2}$. The final partial bin is harmless. Freeze the final partial block of a word. Declare a full block good if it has at most $C D$ active digits. For a sufficiently large absolute $C$ its bad probability is $\le e^{-3D}$ by the binomial bound. Freeze the bad block locations and all their digits, absorbing their sums into the target. The remaining good blocks are independent with the conditional good law.

When processing a good block from largest weights to smallest, its necessary target includes contributions from still unfixed good blocks only. Each such block has at most $CD$ digits. At physical times $D+u$ relative to the present block origin, this tail is a sum of the functions $e^{-l_i(D+u)}$ with signed coefficients. Multiply coordinate $i$ by $e^{l_i D}$, then take successive Newton divided differences in the nodes $l_i$. Every resulting tail coordinate is $O_{r,\delta}(D)$ uniformly in the gaps between the nodes. In fact the divided difference of order $k$ of $e^{-lu}$ is bounded by $u^k e^{-\delta u}/k!$, by its simplex integral. For $u$ in the successive intervals $[jD,(j+1)D)$ use the supremum of this bound on the interval and sum over blocks. That sum is bounded in terms of $k,\delta$ for $D\ge1$. The determinant of the coordinate change has modulus $e^D/|\Delta(l)|$ where $\Delta(l)=\prod_{i<j}(l_j-l_i)$.

Use the first $r$ singleton bins whose starting times are separated successively by at least two scaled units, skipping the intervening bins after each selection. Conditional on bin counts, the selected signs and all other digits, each selected position is uniform on its bin, independently. Selection and goodness depend on counts. If the last selected bin ends at scaled time $t$, add independent jitter uniform on $[0,h]$ to each selected position time. The new times are independent uniform continuous variables on the bin intervals. In the transformed coordinates the perturbation is $O_{r,\delta}(h(1+D)^r e^D)=o(1)$. Indeed differentiate $e^{l(D-u)}$ in $u$ and up to $r-1$ times in $l$, with $0\le u\le D$ and $l\le1$. Thus the transformed sum of the selected terms must fall inside a translated box of volume $O_{r,\delta}((1+D)^r)$ whenever the discrete return was possible.

At sorted times $u_j$ inside the chosen bins the derivative matrix before the coordinate change has entries $-\epsilon_j l_i e^{-l_i u_j}$. Factoring $e^{-l_i u_r}$ from its rows reduces the exponential determinant to $\det[e^{l_i(u_r-u_j)}]$. For ordered nonnegative nodes $l_i,y_j$,
```math
 |\det[e^{l_i y_j}]|\ge
       |\Delta(l)\Delta(y)|\Big/\prod_{k=0}^{r-1}k!.
```
Expand the exponential series and use Cauchy–Binet. Every generalized Vandermonde minor with increasing nonnegative nodes and increasing integer exponents is nonnegative, by the ordinary Vandermonde times a Schur polynomial with nonnegative coefficients. Keeping exponents $0,\ldots,r-1$ proves the inequality, including a zero node by continuity. Since the selected intervals are separated by at least one, the transformed Jacobian has modulus $\ge c_{r,\delta}e^{D-t}$. The map is injective on their product. For two points in that product, form the matrix of derivative columns averaged along their respective coordinate segments. Its determinant is the average of determinants of columns at ordered times; all have the same strict sign. Its product with the vector of input differences is the output difference. This proves injectivity, including when one input coordinate is unchanged. Change of variables now bounds the conditional probability by
```math
 C_{r,\delta}(1+D)^r(2/\theta)^r e^{t-D}.
 \tag{2}
```

The singleton probability per bin of scaled length $b=h\lfloor\theta/h\rfloor$ is $b(1-h)^{b/h-1}=b(1-O(\theta))$. The waiting time to the $`r`$th selected bin has survival probability through scaled time $t$ bounded by $(1+D/\theta)^{O_r(1)}e^{-(1-O(\theta))t}$. Indeed specify the at most $r-1$ previous successes. Apart from $O(r)$ skipped scaled time and the specified bins, every earlier bin had to fail. Combining this estimate with (2), summing over possible last bins, and including the case of too few successes yields $e^{-D+o(D)}$ for the necessary single-block test. Conditioning the block good costs at most $(1-e^{-3D})^{-1}$. Its tested target may depend on all previously exposed blocks, since the remaining tail box and the probability bound are uniform in translation. Multiplying the conditional bounds and averaging the independent bad indicators gives a native return probability at most $(e^{-D+o(D)}+e^{-3D})^{\lfloor N/B\rfloor}$. All estimates are uniform for fixed $r,\delta$. For $r=1$ this is the singleton position estimate directly.

## Bounded complex logarithms

The same return estimate holds if the selected conjugates are $e^{h z_i}$, where the distinct nodes form a conjugation-invariant list, $\delta\le\mathop{\mathrm{Re}} z_i$, $|z_i|\le M$ and $\sum_i\mathop{\mathrm{Re}} z_i=1$, with fixed $r,\delta,M$. Each complex pair contributes two real coordinates. Use the real coefficients of the interpolation polynomial in $z$ of degree below $r$ for the values $e^{Dz_i}$ times the respective readings. This gives $r$ real coordinates because the data respect conjugation. The usual power-basis coefficients are bounded linear combinations of Newton coefficients, uniformly for nodes bounded by $M$. The divided-difference simplex integral still applies to the entire function $e^{-zu}$ along the complex simplex. Its modulus is bounded as in the real proof since the convex hull lies in $\mathop{\mathrm{Re}}z\ge\delta$. The tail-box and jitter bounds therefore remain valid, with constants depending on $M$. The jitter bound also holds with an additional constant power of $1+D$, since $\max \mathop{\mathrm{Re}} z_i\le1$.

For fixed chunk length $L$ define
```math
 A_z(v_1,\ldots,v_r)=\frac{\det[e^{-z_i v_j}]}{\Delta(z)}.
```
This extends continuously, indeed holomorphically, through coincident nodes by divided differences. None of the resulting functions of the real $v_j$ is identically zero. In its expansion at $v=0$ the lowest homogeneous part is $\pm\Delta(v)/\prod_{k=0}^{r-1}k!$, independently of $z$. Its zero set in $[0,L]^r$ has Lebesgue measure zero, also for repeated limiting nodes. Uniformly on the compact node family, the measure of $|A_z|\le c$ in this cube tends to zero with $c\downarrow0$. Otherwise take convergent nodes, use uniform convergence on the cube, and let $c$ decrease to zero for the limiting function.

Take $L$ large and fixed first. Choose $c_L>0$ so that the sublevel set $|A_z|\le3c_L$ has volume $<e^{-2L}$ uniformly. Then choose sufficiently narrow bins of scaled length near $\theta_L$ so the oscillation of $A_z$ on each bin rectangle is $<c_L$. We may require $\theta_L\to0$. Tile a chunk by these bins, with actual length in $[L-2\theta_L,L]$. It succeeds if its first $r$ singleton bins exist and their full product rectangle satisfies $|A_z|>c_L$. The probability of fewer than $r$ singleton bins is $e^{-L+o(L)}$, by the binomial formula as $L\to\infty$ and then $h$ sufficiently small for each $L$. For clarity its polynomial factor is $O_r((1+L)^r)$, since one may bound $\binom{K}{i}p_0^i\le(Kp_0)^i/i!$ with $Kp_0\le L$, independently of the number of bins. For any ordered $r$ distinct bins, the probability they are all singleton is at most the volume of their time rectangle: each bin has singleton probability at most its scaled length times $(1-h)^{b/h-1}\le1$ relative to that length. The failing rectangles lie in the indicated sublevel set by oscillation, and are disjoint as bin tuples. Thus a chunk fails with probability at most $e^{-L+o(L)}$. Success depends only on bin counts and their indices.

Tile a full block by chunks, writing $D$ for its actual scaled length. In its first successful chunk, beginning at scaled time $t$, use the indicated $r$ fresh positions. In interpolation coefficients the Jacobian determinant has modulus
```math
  e^{D-t}\Big|\prod_i z_i\Big|\,|A_z(v_1,\ldots,v_r)|,
```
where $v_j$ are measured from the chunk start. Indeed the complex evaluation Vandermonde from real interpolation coefficients has determinant $\Delta(z)$, and the derivative columns in those coefficients are real. Taking the determinant after applying its inverse gives the formula with no change in dimension. The product $\prod_i |z_i|$ is at least $\delta^r$. On the bin rectangle the determinant never vanishes, and the same real secant-column argument proves injectivity. The translated box then costs at most $C_{r,\delta,M}(1+D)^r(2/\theta_L)^r c_L^{-1} e^{t-D}$. The probability of no successful chunk before $t$ is at most $e^{-(1-o_L(1))t}$ by independence. Conditioning on all counts leaves the selected positions uniform; the bad-block conditioning is handled after bounding the event just as above.

For each $L$ take an integer number of chunks so large that $D\gg L$ and $|\ln c_L|+r\ln(2/\theta_L)=o(D)$ as $L\to\infty$. Then take $h$ sufficiently small at each stage for the bin rounding and jitter bounds, in particular $D=o(\ln(1/h))$. This diagonal choice is possible without any quantitative sublevel theorem. Summing over the first successful chunk and including total failure gives $e^{-(1-o(1))D}$ per block. The bound is uniform on the compact node family. Taking $N\to\infty$ first deals with the incomplete last block.

The Fourier characteristic function of one ternary digit is $1-h(1-\cos\theta)$. For $h\to0$ it differs multiplicatively from $e^{-h(1-\cos\theta)}$ by $e^{O(h^2)}$ uniformly in $\theta$. Integration on the character torus counts native zero returns by orthogonality. The preceding bound therefore gives $0\le P_\beta(h)=o(h)$. The lower bound is Jensen since the mean cosine is zero.

## Choosing the power and restoring its exact rate

We reduce the general case of (1) to the bounded complex logarithms proved above. It suffices to treat a subsequence of any proposed counterexample. Pass to fixed $r\le1/\delta$ selected conjugates. Write $\vartheta\in(\mathbb R/\mathbb Z)^r$ for their arguments divided by $2\pi$. There are integers $k$ along a further subsequence with $kH\to0$ and $`\|k\vartheta_i\|\le CkH`$ for all selected arguments, for some finite subsequence-dependent $C$.

Here is a qualitative proof of this simultaneous approximation statement. Take a local Hausdorff subsequential limit of the closed subgroups $`\{(jH,j\vartheta):j\in\mathbb Z\}`$ in $\mathbb R\times(\mathbb R/\mathbb Z)^r$. Such a limit follows by compactness for closed subsets in the one-point compactification, retaining the finite part. It is a closed subgroup $G$ since bounded approximating sequences may be added and negated. Its projection onto $\mathbb R$ is surjective: for each real $t$, take $j$ nearest $t/H$ and extract a limit in the compact torus. A closed subgroup is a Lie group and has countably many components here. Its connected component must have a nonvertical Lie algebra direction, since otherwise its projection would be countable. Thus $G$ contains $(t,tv\bmod1)$ for some fixed $v$ and all real $t$. Approximate these points first at fixed $t=1/j>0$ with error $<t^2$, then diagonalize $j\to\infty$. The resulting positive integer powers have the claimed bounds. [Etingof, closed subgroup theorem 3.13](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf#page=27)

Set $\beta=\alpha^k$ and $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]\le k$. Every conjugate of $\beta$ has exactly $e$ preimages among the conjugates of $\alpha$. The selected set is a union of these fibers because it was selected by modulus. There is at least one such fiber, so $e\le r$. The sum $h$ at the distinct selected images is $kH_\delta/e$, which tends to zero. Taking principal arguments, the nodes $z_i=h^{-1}\log\beta_i$ there have real parts bounded below by $\delta$, sum of real parts one, and bounded moduli because $H_\delta\ge\delta H$. Principal logarithms respect conjugation after the scaled arguments have become small. The preceding argument applies to give $P_\beta(h)=o(h)$.

For every $k$, including when $e$ does not divide $k$, the native pressures obey
```math
 P_\alpha(t)\le (e/k)P_{\alpha^k}(kt/e).
 \tag{3}
```
Split a word of width $kJ$ into residue classes of exponents modulo $k$. Take all $k$ cyclic translates of $e$ consecutive residues; each residue is covered $e$ times. The $e$ powers indexing any one such translate are independent over $\mathbb Q(\beta)$, since before wrapping they are a multiple of $1,\alpha,\ldots,\alpha^{e-1}$ and wrapping multiplies the individual entries by nonzero powers of $\beta$. Restriction of Haar to the additive subgroups generated by the $e$ respective lanes gives independent Haar characters on them, since their sum is direct. Applying Hölder with the $k$ equal exponents to the cover proves the finite-width inequality and then (3). Inserting $t=H_\delta$ proves (1). Squaring negative real conjugates alone is the special case $k=2$. Moreover, for *any* sequence of powers $k$, putting $\beta=\alpha^k$ and $H_\beta=kH/e$, convex duality gives $I_\alpha(s)/H\ge I_\beta(s)/H_\beta$. Thus the sharp slope persists whenever one can choose powers with $H_\beta\to0$ and the expanding logarithms of $\beta$ satisfy the concentration criterion, even if the original conjugates divide their measure among arbitrarily many equal-modulus radicals. At a full-degree radical with $e=k$, the $k$ residue lanes are independent, so their limiting pressures actually agree.

## A finite-prime comparison with the native limiting rate

At an eligible prime $p$ let $n=\lceil\log_2p\rceil$, and suppose the largest dissociated subset of its ordinary powers has size $b=o(n)$. The measured-rank lift provides a marked nontorsion unit $\alpha$ with $H=O(b/n)$ and a slope cutoff $w\asymp n/b$. The order cutoff $`\mathop{\mathrm{ord}}_p x>2n^2`$ suffices. Uniformly at $0\le t\le1$, the finite log moment per site at $x$ is at most $P_\alpha(t)+e^{-2w+O(\ln(2+w))}$. Consequently
```math
 \Pr_h(C_n(h,x)\ge s)\le
 \exp\{-n[I_\alpha(s)-e^{-2w+O(\ln(2+w))}]\},\quad 0\lt s<1
```
for each fixed $s$ and sufficiently large $n$. The width error refers to the prime lift; no convergence rate in the degree of the native source is used. [The measured-rank plateau and its high lattice](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Indeed truncate the Fourier series of $e^{t\cos\theta}$ at $K=\lceil Cw/\ln(2+w)\rceil$. Its coefficients are nonnegative by its exponential power series. The omitted absolute sum is at most $\sum_{j>K}1/j!$ times an absolute constant, hence $O(e^{-3w})$ for a sufficiently large $C$. The retained polynomial is positive everywhere and differs from the original factor multiplicatively by $1+O(e^{-3w})$. Use its coefficients as unnormalized digit masses. The prime integral counts all modular returns, while the native integral counts the zero native endpoint, which has largest mass since the retained Fourier product is nonnegative. In a modular fiber the projected digit words lie in a translate of the high lattice and in a ball of radius $K\sqrt n$. This lattice, divided by $e^w$, is weakly stable. A Gaussian of width $e^w/\sqrt{C'w}$ bounds the number of possible projections by $\exp[O(nK^2we^{-2w})+O(ne^{-3w})]$ by the stable theta bound, increasing $C'$ if necessary. Equal projections give equal native endpoints. Thus the prime integral is at most the native integral times this factor and the truncation error. Native finite log moments are superadditive in width, by retaining the configurations returning separately on both pieces of the nonnegative-coefficient expansion. Hence each is bounded by its width times the limiting pressure. Finally the fixed point gives $P_\alpha(t)\ge t-H$, so the dual supremum for $I_\alpha(s)$ may be restricted to $t\le H/(1-s)<1$. Markov proves the claim. At a *fixed* unit of $H<\ln2$ the cited prime large-deviation theorem supplies the matching rate at every reduction as $p\to\infty$.

## An explicit universal coefficient for the half cutoff

There is also a bound requiring no size condition on any expanding conjugate:
```math
 \liminf_{H\to0}\frac{I_\alpha(1/2)}{H}>0.20583.
 \tag{4}
```
Here and in (1) a limit as $H\to0$ ranges over nontorsion algebraic units if such a sequence exists. For $v>0$ let $\Phi_v(\theta)$ be the characteristic function in radians of the integer discrete Gaussian with probabilities proportional to $e^{-j^2/(2v)}$. Put $\Theta(v)=\sum_{j\in\mathbb Z} e^{-2\pi^2 vj^2}$. Jacobi's triple product expresses $\ln\Phi_v(\theta)$ as a convergent sum of logarithms of positive affine functions of $\cos\theta$:
```math
 \ln\Phi_v(\theta)=\sum_{k\ge1}\ln\left(
  1-\frac{2q^{2k-1}}{(1+q^{2k-1})^2}(1-\cos\theta)\right),
 \qquad q=e^{-1/(2v)}.
```
Concavity and the endpoint chord give $e^{-t(1-\cos\theta)}\le\Phi_v(\theta)$ for $t=-\tfrac12\ln\Phi_v(\pi)$. At a unit of log measure $a$, the Gaussian innovation comparison bounds the integral of a width-$`N`$ product of these characteristic functions by $[e^{-a}\Theta(ve^{-2a})/\Theta(v)]^N$. [Jacobi triple product](https://dlmf.nist.gov/20.5#E3) · [Gaussian innovation comparison](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Choose an integer $R$ nearest $a/H$ for a fixed trial $a>0$. There exists $k$ with $k=R[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$: start at $k=R$, iterate this formula, and observe that the powers divide successively and are bounded by $R\deg\alpha$. The powered unit then has log measure $a'=RH\to a$. Use (3), the chord majorant and Chernoff at tilt $t/R$. This gives the lower bound
```math
 1+\frac{\ln\Theta(v)-\ln\Theta(ve^{-2a})+
                       \tfrac14\ln\Phi_v(\pi)}{a}
```
on the left side of (4). For $a=99/200,v=38/125$ the three function values lie respectively in $(1.00495393,1.00495395)$, $(1.21538314,1.21538316)$ and $(0.44398332,0.44398335)$, giving a bound greater than $0.20583$. These intervals follow by summing the Gaussian series for each theta value and both alternating and positive series for $\Phi_v(\pi)$ through $|j|=8$. For every series $\sum e^{-c j^2}$ involved, the omitted absolute sum is at most $2e^{-81c}/(1-e^{-19c})$. The finite-prime comparison transfers this coefficient with its stated width error. In particular at a sequence of marks with $-\ln\Pr(C_n\ge1/2)=O(n L(n))$ and $L(n)\to0$, the fixed-cutoff rank bound gives $b=O(n L(n))$, hence the error is $o(L(n))$ and $H\ge L(n)$ for the marked degree $O(b)<n$. This yields the same coefficient for the every-prime lower bound normalized by $nL(n)$. [Fixed-cutoff cosine tail and dissociated rank](../2026-12-09/counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md)

A second harmonic improves (4) to **$`0.2456`$**. Take $a=(\ln3)/2$, $v=1/(2\ln4)$ and $g(\theta)=\ln\Phi_v(\theta)$. Under Haar the doubled character also has Haar law. Hölder therefore bounds the width-$`N`$ mean of the product of $\exp((9g(\theta)+g(2\theta))/10)$ by the same $e^{-KN}$ as for $\Phi_v$, where at the indicated measure $a$ Poisson summation gives
```math
 K=\ln\frac{\sum_{j\in\mathbb Z}4^{-j^2}}{\sum_{j\in\mathbb Z}4^{-3j^2}}
 >0.37989.
```
In the powered-source argument its measure $a'$ tends to $a$, so its Gaussian cost tends to $K$. The scalar inequality
```math
 -\big(9g(\theta)+g(2\theta)\big)/10
              \le 0.489901(1-\cos\theta)
 \tag{5}
```
gives $\liminf_{H\to0} I_\alpha(1/2)/H\ge(K-0.489901/2)/a>0.2456$. It uses the same original cosine statistic, since the doubled character enters only through Hölder's inequality.

Here is a rational certificate for (5). Put $R_j(y)=(1-T_j(y))/(1-y)$ with the removable endpoint filled, where $T_j$ is the Chebyshev polynomial. The triple product has coefficients $g(\theta)=\sum_{j\ge1}d_j(\cos(j\theta)-1)$ with $d_j=2(-1)^{j+1}4^j/[j(16^j-1)]$. In the ratio of the two sides of (5) before its constant, the terms beyond $j=12$ cost at most $(13/10)(32/15)\sum_{j\ge13}j4^{-j}<10^{-6}$, since $0\le R_j\le j^2$. For the first twelve terms use $R_j=j+2\sum_{i=1}^{j-1}(j-i)T_i$. On each quarter of $0\le u=(1+y)/2\le1$, every Bernstein coefficient of $0.4899-\sum_{j\le12}d_j(9R_j+R_{2j})/10$ is positive. The following calculation verifies this remaining claim using exact arithmetic.

```python
from fractions import Fraction
from math import comb
import sympy as sp

u = sp.Symbol("u")
T = [sp.Poly(1, u), sp.Poly(2*u-1, u)]
for i in range(2, 24):
    T.append(2*T[1]*T[-1] - T[-2])

def R(k):
    return k + 2*sum((k-i)*T[i] for i in range(1, k))

Q = sp.Poly(sp.Rational(4899, 10000), u)
for k in range(1, 13):
    d_k = sp.Rational(2*(-1)**(k+1)*4**k, k*(16**k-1))
    Q -= d_k*(9*R(k) + R(2*k))/10

degree = Q.degree()
coeff = [
    sum(Fraction(comb(i, j), comb(degree, j))*Fraction(Q.nth(j))
        for j in range(i+1))
    for i in range(degree+1)
]

def halves(v):
    rows = [v]
    while len(rows[-1]) > 1:
        last = rows[-1]
        rows.append([(a+b)/2 for a, b in zip(last, last[1:])])
    return [r[0] for r in rows], [r[-1] for r in reversed(rows)]

quarters = [part for half in halves(coeff) for part in halves(half)]
assert all(min(part) > Fraction(154, 10**6) for part in quarters)
```
