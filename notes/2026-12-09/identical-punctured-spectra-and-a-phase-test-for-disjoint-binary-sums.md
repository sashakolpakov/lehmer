# Identical punctured spectra and a phase test for disjoint binary sums

For a multiplier $x\in\mathbb F_p^\times$ at an odd prime, let $D_x$ be the transition operator $f(v)\mapsto\mathbb E f(xv+B-B')$ for independent fair bits. Let $K_x$ be its compression after deleting zero. There is a positive proportion of primes with two multipliers of the same order greater than $\sqrt p$ at which even the full punctured operators are unitarily equivalent, but the unsigned disjoint-representation counts at natural width differ exponentially.

## Conjugacy with the negative multiplier

Reflection $Rf(v)=f(-v)$ commutes with $D_x$, and symmetry of the digit law gives $D_{-x}=RD_x$. Reflection preserves the deleted state, so the same statements hold for $K_x$. At every order, even powers agree as labeled matrices. The scalar return probabilities agree at odd times as well since $R\delta_0=\delta_0$. The determinant ratio $\det(I-zK)/\det(I-zD)$ is identical: the even blocks coincide between the two walks and the odd block of each walk is untouched by deleting zero and cancels in its ratio.

If $4\mid q=\operatorname{ord}_p(x)$, then $-x=x^{1+q/2}$ generates the same subgroup of order $q$. On each nonzero frequency orbit choose $t_0$ and permute $t_0x^j\mapsto t_0(-x)^j$; fix frequency zero. In the orthonormal Fourier basis $D_x$ sends the mode $t$ to the mode $xt$ with weight $\cos^2(\pi t/p)$. The permutation replaces each frequency by itself or its negative and thus preserves every weight. Its unitary operator intertwines $D_x,D_{-x}$ and fixes the physical vector $\delta_0$, whose Fourier coefficients are constant. Restriction to its orthogonal complement intertwines $K_x,K_{-x}$. In particular all eigenvalue counts in all annuli and sectors agree. For completeness if $4\nmid q$, the orders of $x,-x$ differ. Every Fourier weight is strictly positive, so the first positive power $j$ with $\operatorname{Tr}D_x^j>1$ is $q$. Their full spectra then differ, and the equality of the determinant ratios implies their punctured spectra differ as well.

The same unitary works simultaneously for every symmetric digit distribution, since each of its Fourier weights is even in $t$. Thus products of the compressed operators agree up to unitary conjugacy also for arbitrary schedules of symmetric noise and erased digit sites.

Take $x$ reducing the positive Lehmer number $\lambda$ of degree ten. No nonzero residue has seven disjoint representations on the first $n=\lceil\log_2p\rceil$ powers at sufficiently large $p$. Indeed all equalities lift by the norm bound $n^{10}\lambda^n<p$ and the positive real place allows at most six. At $-x$, for every fixed $r$, exponentially many distinct nonzero residues have $r$ disjoint representations, all on one cardinality layer. Also the *ordinary* masked binary sum distributions at the two marks differ only by a translation at every mask and width: complement the bits at odd exponents. Thus even their ordinary support sizes and entropies agree exactly. [Six-row cap](how-many-disjoint-positive-representations-can-share-one-value.md) · [Negative-root construction](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

For seven rows there is a direct certificate of width 113. Let $\eta=-\lambda$. In each row of the table take both integer sites $56-i$ and $56+i$ for every displayed $i$.

| Row | Offsets |
| --- | --- |
| 1 | 2, 3, 5, 13, 25, 26 |
| 2 | 10, 17, 20, 21, 27, 28 |
| 3 | 4, 8, 18, 22, 24, 29 |
| 4 | 23, 30, 31, 32, 40, 41 |
| 5 | 12, 35, 37, 42, 44, 45 |
| 6 | 7, 14, 36, 46, 50, 53 |
| 7 | 11, 19, 47, 49, 51, 56 |

The 84 sites are distinct and each row sums to $-\eta^{56}$. One verifies each identity by dividing $T^{56}+\sum_i(T^{56-i}+T^{56+i})$ by $T^{10}-T^9+T^7-T^6+T^5-T^4+T^3-T+1$; all seven remainders are zero. Use $b=\lfloor n/113\rfloor$ disjoint blocks and select exactly $\lfloor b/2\rfloor$ of them. This gives at least $\binom{b}{\lfloor b/2\rfloor}$ distinct nonzero targets for large $n$, all at cardinality $12\lfloor b/2\rfloor$: each target encodes the selected blocks in base $\eta^{113}$, whose absolute value exceeds two. At natural width the count is at least $p^{1/113-o(1)}$ by faithful reduction. This seven-row bound is independent of the qualitative covering input used for general $r$.

For the required prime supply let $F=\mathbb Q(\lambda)$. It has a real embedding and $\lambda$ is positive there. It is a nonsquare in $F$ by the simple nonsquare reduction $17\bmod 23$ of its minimal polynomial. Hence $-1,\lambda,-\lambda$ are nonsquares in $F$, and $F(i,\sqrt\lambda)/F$ is biquadratic. Chebotarev counts $(1/4+o(1))X/\ln X$ prime ideals of $F$ over degree-one reductions in $X<p\le2X$ with Frobenius fixing $i$ and negating $\sqrt\lambda$. Then $p\equiv1\pmod4$ and $x$ is a nonsquare in $\mathbb F_p$, so $4\mid\operatorname{ord}_p(x)$. Low orders among these pairs each charge at least $\ln X$ to the log norm product of $\lambda^j-1$ over multiples of four up to $\sqrt{2X}$. The log product is at most $(X/4)\ln\lambda+O(\sqrt X)$. Dividing the count of high-order pairs by ten gives lower dyadic prime proportion at least $(1-\ln\lambda-o(1))/40$. Thresholds for the fixed-$r$ packing may depend on $r$. [Simple-root and norm computations](the-least-period-that-removes-repeated-nonzero-subset-sums-in-a-radical-family.md)

## A Fourier observable that retains disjointness and the common endpoint

For the two-representation problem, fix any set $M$ of exponent sites and a size $j\ge1$. Let $A(s)$ count ordered pairs of disjoint $j$-subsets of $M$ both summing to $s$. Write $e_p(u)=\exp(2\pi i u/p)$. The following observable uses one auxiliary frequency $\xi$:
$$
 G(t)=\frac1p\sum_{\xi\in\mathbb F_p}[u^jv^j]
   \prod_{i\in M}\bigl(1+u\,e_p((t+\xi)x^i)+v\,e_p(-\xi x^i)\bigr)
   =\sum_s A(s)e_p(ts).
$$
Each factor assigns its site to at most one subset, and the $\xi$ average enforces equality of the two sums. To remove the zero endpoint put $H_a(t)=2G(t)-G(t+a)-G(t-a)$ and
$$
 \Delta_a=H_a(0)^2-|H_a(a)|^2 .
$$
Only $G(0),G(a),G(2a)$ are needed since $G(-a)=\overline{G(a)}$. For every $a\ne0$, $\Delta_a$ is the determinant of the two-by-two Gram matrix of $1$ and $s\mapsto e_p(as)$ with weights $(2-2\cos(2\pi as/p))A(s)$. It vanishes **exactly when at most one nonzero residue** has a disjoint pair of the specified size. With the mask criterion this gives an exact three-phase test for exponential binary growth. The missing step is to prove existence of the required positive-density mask. [Two-representation criterion and prime quantifiers](a-two-representation-test-using-only-unsigned-masks-and-fourier-moments.md)

The marked observable distinguishes the two isospectral walks already for two rows of fixed size $j=13$. Add the central site $56$ to the first row of the table to get a thirteen-site zero sum at $-\lambda$, and take two disjoint translates. Hence $A_{-x}(0)>0$ for all sufficiently large widths and $A_x(0)=0$ by positivity and norm transfer. For the full mask at this fixed $j$, the two supports together have size at most $2\binom nj<p$ at large primes. If $G_{-x}(a)=G_x(a)$ for any $a\ne0$, then the integer polynomial with coefficients $A_{-x}(s)-A_x(s)$ in residue order and degree at most $p-1$ vanishes at a primitive $p$th root of unity. Its coefficients must all be equal by divisibility by $\Phi_p$. They vanish at a residue outside both supports and differ at zero, a contradiction. Thus even $G(1)$ separates these examples exactly. This is an algebraic distinction; the argument supplies no lower bound on the separation between those two complex values.

There is also an exact dimension-independent lower bound for a nonzero averaged determinant with these unnormalized counts. For $p>3$,
$$
 \frac1p\sum_a\Delta_a
  =\sum_{\{s,t\}\subset\mathbb F_p^\times,\ s\ne t}
   \left(6+4\,\mathbf1_{\{s=-t\ \mathrm{or}\ s=2t\ \mathrm{or}\ t=2s\}}\right)A(s)A(t).
$$
Indeed the pair contribution to the Gram determinant is $A(s)A(t)$ times $|(1-X)(1-Y)(X-Y)|^2$, with $X=e_p(as),\ Y=e_p(at)$. Up to an overall sign its six frequencies are $s+2t,2s,t$ with plus signs and $2s+t,2t,s$ with minus signs. A frequency from one sign cannot equal one from the other for nonzero distinct $s,t$. Within each triple the frequencies are distinct unless $s=-t$, $s=2t$ or $t=2s$. In each exceptional case exactly one pair in each triple coalesces. Orthogonality therefore gives respectively six or ten. In particular the average is either zero or at least six. This lower bound certifies two distinct repeated targets when present; the arithmetic question concerns choosing a dense mask on which the determinant vanishes at every size.
