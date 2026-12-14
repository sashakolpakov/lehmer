# Two tests for the proof proposed in the third weighted subset sums manuscript

Version 3 of *Weighted subset sums of powers in a prime cyclic group* adds Sections 19 and 20. Either (F5), the bound on the finite linear program, or (A6), the one-sided bound on the prime-power correlations, would imply a fixed positive retained fraction. Both estimates for the required infinite-order inputs remain open. The twelve linear-program values and all six projected-correlation rows in the manuscript reproduce at their displayed precision.

## One integral example tests both routes

Let $n$ be the product of all odd primes up to $y$, take $g=\Phi_n$, and put $d=\varphi(n)$. Its roots are simple, and they equidistribute on the circle as $y$ tends to infinity. Indeed, for a fixed nonzero frequency $k$, the Ramanujan sum has absolute value at most $\gcd(k,n)\le |k|$, while $d\to\infty$. Two different estimates from the manuscript fail on this same family if the infinite-order hypothesis is dropped.

**The uniform approximation in Section 19.** For every fixed $B$ and all large $y$, every positive integer $h$ and every product $R$ of $1\pm T^m$ with $\deg R\le Bhd$ satisfy
```math
     h^{-1}\ln\|g^hR\|_\infty \ge \ln(n/d)-O_B(1).
```
The right side tends to infinity. Indeed $n/d=\prod_{3\le p\le y}(1-1/p)^{-1}\asymp\ln y$ by Mertens' theorem. Choose a prime $L$ between $n/(2d)$ and $2n/d$. Eventually $L$ is odd and less than $y$, so $L\mid n$. At $q=n/L$ the geometric mean of $|g|$ over the primitive $`q`$th roots is exactly $L$. The primitive-root lower estimate for signed binomial products gives
```math
      h^{-1}\ln\|g^hR\|_\infty
       \ge \ln L-(1+B)\ln((1+\sqrt5)/2)\,dL/n.
```
This proves the claim. The same argument with a fixed prime $L>A$ shows that attaining any fixed amplitude $A^h$ costs $\deg R/(hd)\gg_A n/d$ for large $y$. For nontorsion sources, a Vandermonde product at the $`q`$th powers gives a complementary upper bound on these same primitive-root averages. [Lower certificate and nontorsion upper bound](a-cyclotomic-resultant-test-for-flattening-by-binomial-factors.md)

**The 21 prime dilations in Section 20.** Fix any of the primes $101\le\ell\le199$. Raising the roots to the $`\ell`$th power gives precisely the primitive roots of order $n/\ell$, each with multiplicity $\ell-1$. Denote the resulting monic polynomial by $g_\ell$. Thus $g$ and $g_\ell$ are coprime, $g_\ell\equiv g\bmod\ell$, and $|\mathop{\mathrm{Res}}(g,g_\ell)|=\ell^d$. With the manuscript's smoothing $r=e^{-1/d}$, let $v_k$ be its folded trace vectors and $Q$ its projection off the primitive-order vectors. Even if all orders up to $H=\lfloor\sqrt{d/\ln d}\rfloor$ are removed, each of the 21 projected pairings satisfies
```math
     d^{-1}\langle Qv_1,Qv_\ell\rangle\le \tfrac12-\ln\ell+o(1).
```
In fact the off-diagonal kernel inequality against $g_\ell$ gives the stated bound before projection. All simple root sets used here have order greater than $H$, so the same integer resultant bound gives $\langle v_k,u_m\rangle\le\varphi(m)/2$ for $m\le H$. The simple root set of $g_\ell$ has size $d/(\ell-1)$ and nonzero integral discriminant. Its squared norm is at most $(d/(\ell-1))\ln(2d)+d/(2(\ell-1)^2)$ by the kernel bound. Multiplication by $(\ell-1)^2$ therefore gives $`\|v_\ell\|^2=O_\ell(d\ln d)`$. These are exactly the hypotheses in the Gram-matrix argument for the lower bound on the projected-away pairing, with $s=1$. Its cost is $O_\ell(d/\sqrt{\ln\ln d})=o(d)$. It follows that the sum of the negative parts of the averaged block correlations exceeds $3d$ for all sufficiently large $y$. The argument applies also to the smaller cutoff in the manuscript. [Projection estimate and proof](how-much-prime-power-trace-energy-survives-the-cyclotomic-projection.md#removing-the-small-cyclotomic-orders)

The same prime $L$ chosen for the signed-binomial bound also makes the normalized projected correlation tend to minus infinity. In fact the following sharper bound holds for every prime $\ell\mid n$, uniformly also in the smoothing $r=e^{-s/d}$ for $0<s\le1$:
```math
 d^{-1}\langle Qv_1,Qv_\ell\rangle
     \le s/2-\ln\ell+O(s^2\ln y/y).
```
Here $Q$ uses the indicated smoothing and the same cutoff $H$. For a proof write $N=n$ or $N=n/\ell$. For each $m\le H$ the boundary logarithmic pairing of the primitive orders $N,m$ is zero. Indeed $N$ is squarefree with largest prime factor at most $y$, and $N/y>H$, so $N/m$ cannot be a prime power. The cyclotomic resultant therefore has absolute value one. [Cyclotomic resultant formula](https://arxiv.org/abs/1611.06783)

For an angular difference $t$ in turns, moving in from the boundary changes the negative log kernel by
```math
   \frac{s}{2d}-\frac12\ln\!\left(1+
       \frac{\sinh^2(s/(2d))}{\sin^2(\pi t)}\right).
```
Bound the sum of the nonnegative logarithms using all pairs of $`N`$th and $`m`$th roots with nonzero angular difference. Each nonzero multiple of $1/V$ occurs $\gcd(N,m)$ times, where $V$ is their least common multiple. The resulting cost is $O(s m N/d)$ since $\sum_{j\ge1}\ln(1+(C s V/(dj))^2)\ll sV/d$ by integral comparison. For $v_\ell$ multiply by $\ell-1$, and for $v_1$ take multiplicity one. Including the constant kernel shift gives $|\langle v_k,u_m\rangle|\ll s(n/d)m$ in both cases. By the Gram bound with $J=\ln(d/H^2)\asymp\ln y$,
```math
 \|(I-Q)v_k\|^2\ll \frac{s^2(n/d)^2}{J}\sum_{m\le H}\frac{m^2}{\varphi(m)}
      \ll s^2 d\,\frac{\ln y}{y}.
```
For the last sum use $m/\varphi(m)=\sum_{j\mid m}\mu(j)^2/\varphi(j)$ and convergence of $\sum_j\mu(j)^2/(j\varphi(j))$ by its Euler product. Also $H^2\asymp d/y$ and $n/d\asymp\ln y$. Cauchy–Schwarz now bounds the change in each pairing by this uniform error. The resultant between $g$ and $g_\ell$ gives the claimed inequality.

The original finite problem excludes these examples. A primitive $`n`$th root has order $n\le 2\varphi(n)^2$; if its polynomial lifts a collision at width $a$, its degree is at most $a-1$. Also, raising these roots to a fixed odd prime $\ell$ with $\ell\mid n$ merges distinct conjugates. For the polynomial obtained from an admissible failure by (P10), every positive power preserves the number of distinct conjugates. This difference is visible at each of the 21 dilations.

## A bound for the actual roots

For the reduced nontorsion polynomial let $\tau=\ln M(g)$. Take primes between $Y$ and $2Y$ with $Y=\tau^{-2/3}\ln(1/\tau)$, use $r=\exp(-Y\tau/d)$, and remove all primitive orders through $\lfloor\sqrt{d/\ln d}\rfloor$. If $\tau\to0$, then
```math
 \frac{1}{d}\left(\|Qv_1\|^2+
     \frac{1}{\#\{\ell\}}\sum_{\substack{Y\le\ell\le2Y\\\ell\ {\rm prime}}}\|Qv_\ell\|^2\right)
     \gg \tau^{-1/3}\ln(1/\tau).
```
Thus any counterexample would need increasingly large trace energy even after all these projections. The missing step is a smaller upper estimate for those same nontorsion inputs. The current upper bound is $O(\ln d)$ and permits the displayed growth. [Proof with the prime range and smoothing specified](how-much-prime-power-trace-energy-survives-the-cyclotomic-projection.md)

## What the random and pointwise tests establish

In the conjugate-paired random model, the expected sum of the negative block correlations, divided by $d$, is less than $0.235+o(1)$. Nevertheless there is positive limiting lower probability that all 21 signed correlations, divided by $d$, are below any prescribed negative constant. The shared Gaussian trace coordinates give both statements. A uniform bound for the actual algebraic roots therefore requires more than this expectation. [Joint limit and expected negative mass](which-prime-correlations-survive-projection-off-small-cyclotomic-orders.md)

For the auxiliary-polynomial construction in (A8), suppose that averaging its circle test over the $k$ preimages of each angle gives $b\cos t$ to uniform error $\eta$. At additive tolerance $\epsilon$, write $e=\epsilon+\eta$. If $|b|/e$ is large, every integer-polynomial certificate has total weighted degree at least a constant times $k b^2/(e\ln(2+|b|/e))$. Smooth measures approaching uniformity can exceed the proposed degree budget while satisfying the negative-block bound. The discriminant of every power of a genuine reduced unit supplies an additional trace estimate that already excludes this single-mode example. [Degree cost and the all-powers discriminant estimate](the-degree-cost-of-an-auxiliary-polynomial-bound-on-the-circle.md)

One can also satisfy all the corresponding numerical pairwise resultant inequalities through a growing range of powers, together with the individual discriminant norm bounds and the prime-power congruences of the Fourier moments. A smooth density satisfying these requirements can still force the summed negative correlations above $3d$. For degrees $d$ that are powers of two, a genuine irreducible reciprocal unit can even realize its first $(\ln d)^{1+1/200+o(1)}$ raw power sums exactly, with distinct conjugates under every power. The construction bounds its absolute logarithmic height by $O((\ln d)^2/d)$ and leaves its logarithmic measure uncontrolled at the scale of the gap. A proof must still link the full Galois orbit to the folded traces in the small-measure regime. [Smooth example with simultaneous prime-power tests](which-prime-power-tests-can-hold-for-a-smooth-circle-measure.md)
