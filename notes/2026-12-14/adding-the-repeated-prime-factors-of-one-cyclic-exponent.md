# Adding the repeated prime factors of one cyclic exponent

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit. Put $d=\deg P$, $H=\ln M(P)$ and assume $H\le B$ for fixed $B$. For $1\le s\le2d$ put
```math
 A_s=\mathbb Z[T]/(P,T^s-1),\qquad R_s=|A_s|,\qquad E_s=\exp A_s .
```
The exponent $E_s$ is the largest Smith invariant of the matrix for multiplication by $T^s-1$ on the power basis modulo $P$. At a prime $\ell$ put $r_\ell=\deg\gcd(P\bmod\ell,T^s-1)$, $k_\ell=v_\ell(E_s)$ and $h_\ell=\max(k_\ell-1,0)$. Define the positive integer
```math
                 W_s=\prod_{\ell\mid E_s}\ell^{r_\ell}
                                \max(d,\ell)^{h_\ell}.
```
Thus the first power of each prime is counted once for each independent generator modulo that prime. Every further power in the single integer $E_s$ is counted with weight at least $d$. This uses no intermediate Smith invariants.

**Uniformly over the entire window** as $d\to\infty$,
```math
                       \ln W_s\le (1+o(1))\ln R_s+o(dH).                \tag{1}
```
In particular, if $H\to0$, then $\max_{s\le2d}\ln W_s/d\to0$. If $\ln W_s\ge d$ at **any** one period, then in all sufficiently large degrees at least $0.67a/9$ positions on the original eligible cyclic list of length $a$ have all their binary subset sums distinct. It suffices that the number of repeated prime factors of $E_s$, counted with multiplicity beyond the first copy of each prime, be at least $d/\ln d$. They can be distributed among arbitrarily many primes. More generally any fixed positive lower bound for $\ln W_s/d$ gives a fixed positive fraction. A uniform positive fraction still needs proof for inputs where all these scores are small.

## A finite inequality before taking limits

For $q\mid s$ let $`U_q=|\mathop{\mathrm{Res}}(P,\Phi_q)|`$. Fix $4\le Q\le d$ and in $W_s$ temporarily replace $d$ by $Q/2$, allowing positive real weights. Call the result $W_s(Q/2)$. Then
```math
 \ln W_s(Q/2)\le \ln R_s+
      \frac{\ln Q}{\ln 2}\left(3\ln s+
                  \sum_{q\mid s,\ q\lt Q}\ln U_q\right).                  \tag{2}
```
We give the local argument since summing the largest Smith depth individually bounded at each prime would multiply the error by the number of primes.

Write $A=\mathbb Z[T]/(T^s-1)$ and $D=\bigoplus_{q\mid s}\mathbb Z[\zeta_q]$, with one evaluation at a primitive root of each order. The inclusion $sD\subset A\subset D$ follows by Fourier inversion and integral traces. The multiplication determinant on either lattice has the same absolute value $R_s=\prod_{q\mid s}U_q$. Fix $\ell\mid R_s$, write $u=v_\ell(s)$, and localize at $\ell$. In the group $D/PD$ choose a local prime above $\ell$ attaining its largest $\ell$-primary exponent $\ell^{k_D}$. Let $q$ denote its order index, $e,f$ its ramification index and residue degree, and $t$ the valuation of $P(\zeta_q)$ with a local uniformizer of valuation one. Then $k_D=\lceil t/e\rceil$, its local contribution to $\ln U_q$ is $tf\ln\ell$, and
```math
                 k_\ell\le k_D+u,\qquad ef\ln\ell\ge\ln(q/2).
```
The first statement follows by multiplying $\ell^{k_D}A\subseteq PD$ by $\ell^u$. For the second, writing $q=\ell^b m$ with $(\ell,m)=1$ gives $e=\varphi(\ell^b)$ and $`f=\mathop{\mathrm{ord}}_m(\ell)`$, with $f=1$ for $m=1$. Hence $f\ln\ell\ge\ln m$. If $e-1\ge b$ this also supplies the factor $\ell^b$. For $(\ell,b)=(2,1)$ or $(2,2)$ it gives $ef\ln\ell\ge\ln(q/2)$ directly, and at $b=0$ the bound is immediate. [Cyclotomic local calculation](the-full-smith-layers-in-the-short-cyclic-resultant-window.md#how-deep-can-one-prime-power-divisor-of-a-smith-invariant-be)

The elementary Smith bound $v_\ell(R_s)-r_\ell\ge h_\ell$ pays for all the extra powers at their actual prime weight. If the chosen $q<Q$, increasing their weight can cost at most $(u+t/e)\ln Q$, since $h_\ell\le u+t/e$. Across all these primes the terms $(t/e)\ln2$ sum to at most $\sum_{q\mid s,\ q<Q}\ln U_q$. Each prime uses only one component.

Suppose next that $q\ge Q$ and $u=0$. Here $A=D$ locally, $e=1$, and all $f$ additive Smith columns of the selected local component have height $k_\ell$. Its contribution above the first layer is $fh_\ell\ln\ell$, already at least $h_\ell\max(\ln(Q/2),\ln\ell)$.

If $q\ge Q$ and $u>0$, the image of $A/PA$ in $D/PD$ contains $\ell^u(D/PD)$ locally. Consequently the orders of the primary parts satisfy
```math
            |\ell(A/PA)_\ell|\ge |\ell^{u+1}(D/PD)_\ell|.
```

The left side is $\ell^{v_\ell(R_s)-r_\ell}$. The selected local component on the right contributes $`f(t-e(u+1))_+\ge ef(k_\ell-2u-2)_+`$ to its logarithm to base $\ell$. Together with the elementary Smith bound, the shortfall from the required weight is at most $(2u+1)\ln Q\le3u\ln Q$. Summing $u$ over the primes dividing $s$ gives at most $\ln s/\ln2$. This proves (2).

## Uniform control of the discarded small orders

Take $Q=d^{1-1/\sqrt{\ln\ln d}}$ for all sufficiently large $d$. The single-order upper estimate for cyclotomic resultants gives
```math
               \ln U_q\ll_B q+\sqrt{dq}\,\ln(3d)\qquad(q\le2d).
```
The number of divisors of $s\le2d$ is at most $\exp(O(\ln d/\ln\ln d))$. For example, split the prime powers at primes $\sqrt{\ln(2d)}$ or smaller, which together contribute at most $(1+\log_2(2d))^{\sqrt{\ln(2d)}}$ divisors. The total multiplicity of the larger primes is $O(\ln d/\ln\ln d)$, and each occurrence contributes at most a factor two to the divisor count. Thus $\sum_{q\mid s,\ q<Q}\ln U_q=o(d/(\ln d)^5)$, uniformly in $s$. Voutier's degree lower bound now makes the error in (2) $o(dH)$. Replacing $Q/2$ by $d$ increases the logarithm by a factor of at most $\ln d/\ln(Q/2)=1+o(1)$, proving (1). [Primitive-order upper estimate](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md) · [Voutier's lower bound](https://doi.org/10.4064/aa-74-1-81-95)

## Converting a score into a percentage

If $H\to0$, the cyclic Vandermonde estimate gives $\ln R_s/d\le\ln v/(v-1)+(v+1)sH/(3d)$ for each integer $v\ge2$. First take the upper limit in degree and then send $v$ to infinity. This proves the assertion about all periods on a failing sequence and the implication at any fixed positive score. [Finite Vandermonde estimate](../../research/lehmer-mahler-measure/degree-uniform-average-of-cyclic-resultants.md#the-period-of-the-first-exponential-count)

For the numerical bound put $L=(\ln R_s)/d$. For positive integers $a_1,a_2$, use the polynomial $(1-X)^{a_1}(1+X)^{a_2}$ at the $`s`$th powers of the conjugates of the unit. The absolute norm of $1+\alpha^s$ is at least one. On the circle, $|1-z|^2+|1+z|^2=4$, so the maximum of the modulus of this polynomial is
```math
 2^{a_1+a_2}w^{a_1/2}(1-w)^{a_2/2},\qquad w=a_1/(a_1+a_2).
```
The maximum modulus principle applied to the polynomial and its reversal extends the estimate to every radius with factor $\max(1,|z|)^{a_1+a_2}$. Divide the log norm estimate by $d(a_1+a_2)$, extend to all $w$ by continuity, and maximize the resulting lower bound at $w=e^{2L}/(1+e^{2L})$. This gives
```math
                 \frac{sH}{d}\ge\frac12\ln(1+e^{2L})-\ln2 .
```
If $\ln W_s\ge d$ then (1) yields $L\ge1-o(1)$ since $H\le B$. With $s\le2d$ one obtains $H\ge\tfrac14\ln((1+e^2)/4)-o(1)>\ln23/18$ for large $d$. The native selection estimate transfers $0.67a/9$ genuinely dissociated sites to the original prime prefix. [Selection and finite-prime transfer](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Two primes contributing at the same Salem input

At degree $d=14$ take
```math
 P=T^{14}-T^{13}-T^{12}-T^{10}+T^8+T^7+T^6-T^4-T^2-T+1 .
```
It is an irreducible Salem polynomial. At $s=12$ the nontrivial invariants are $144,144$. The first-layer product is $36<2^{d/2}$. Even including the whole first-layer product, the repeated powers of two alone give $36\cdot14^3<e^{14}$, and those of three alone give less. Together they give $W_s=36\cdot14^4>e^{14}$. This is a comparison of the scores at one period. The stated 7.4 percent implication from a score of $e^d$ is an asymptotic theorem. The support of $P$ includes adjacent sites, and this signed return is minimal because any proper signed subword with its signs would have the same marked factor but could not be a scalar multiple of $P$.
~~~gp
P=x^14-x^13-x^12-x^10+x^8+x^7+x^6-x^4-x^2-x+1;
T=y^7-y^6-8*y^5+6*y^4+18*y^3-9*y^2-8*y+3;
if(!polisirreducible(P)||P!=x^7*subst(T,y,x+1/x)||polsturm(T,[-2,2])!=6||polsturm(T,[2,5/2])!=1,error("Salem mark"));
if(matsnf(matcompanion(P)^12-matid(14))!=concat([144,144],vector(12,i,1)),error("Smith exponents"));
if(36>=2^7||36*14^3>=(27/10)^14||36*14^4<=(68/25)^14,error("threshold"));
~~~
