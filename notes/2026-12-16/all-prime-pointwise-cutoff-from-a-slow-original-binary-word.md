# An all-prime pointwise cutoff from a slow original binary word

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $S_j$ for the distinct sums of subsets of $1,x,\ldots,x^{j-1}$ and $g=\ln|S_n|/n$. Fix $0<\varepsilon<\ln2$. Suppose the **measured original count** satisfies

~~~math
                g\le(\ln2-\varepsilon)
                      \left(\frac{\ln\ln Q}{\ln Q}\right)^2.             \tag{1}
~~~

Let $T$ be the first width with $|S_T|\ge\sqrt p$, and $C$ the first width with $S_C=\mathbb F_p$. Let $U$ be the first width at which the fair word gives each residue relative probability error at most $1/Q$ from uniform. As $p$ tends to infinity through inputs satisfying (1),

~~~math
        2T-2<C\le U\le 2T\left(1+O_\varepsilon
                          \left(\frac{\ln\ln Q}{\ln Q}\right)\right).
                                                                    \tag{2}
~~~

This implication holds at every sufficiently large prime. It upgrades a logarithmic support profile to actual coverage and relative pointwise mixing. The previous interlacing theorem reached pointwise mixing by discarding the primes dividing nonzero resultants in a catalogue. Here a determinant bound puts each relevant nonzero resultant strictly below the input prime. The hypothesis (1) selects part of the possible slow range. A uniform positive lower bound for $g$ remains open. [Earlier all-prime support profile](../2026-12-15/the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md) · [Interlacing and the catalogue estimate](interlacing-powers-for-pointwise-mixing-of-ordinary-binary-sums.md)

## A resultant with unequal degrees

For monic squarefree integral polynomials $A,F$ of respective degrees $d,b\ge1$ with disjoint roots, and any integer $v\ge1$, put $N=dv+b$. With $H_A=\ln M(A)$ and $H_F=\ln M(F)$,

~~~math
 \ln|\operatorname{Res}(A,F)|
 \le \frac{dv+b/v}{2}\ln N+(N-1)(H_A+H_F/v).                         \tag{3}
~~~

Use the confluent Vandermonde matrix for evaluation on monomials of degrees $0$ through $N-1$. At each root $\alpha$ of $A$ use its first $v$ evaluations of divided derivatives, of orders $i=0,\ldots,v-1$. At a root of $F$ use only evaluation. The entry in column $j$ of a divided-derivative row is $\binom ji\alpha^{j-i}$ for $j\ge i$ and zero otherwise. Its Euclidean row norm is at most $N^{i+1/2}\max(1,|\alpha|)^{N-1}$. By the Vandermonde product formula, the absolute determinant is

~~~math
   |\operatorname{disc} A|^{v^2/2}
   |\operatorname{disc} F|^{1/2}
   |\operatorname{Res}(A,F)|^v .
~~~

The formula follows by replacing each repeated root by $v$ distinct points and taking divided differences before coalescence. The two discriminants are nonzero integers. Applying Hadamard's bound and dividing the logarithm by $v$ proves (3). In particular if $b\le B$ and $d\le B$, the choice $v=\lceil\sqrt{B/d}\rceil$ replaces the coefficient of $\ln N$ by at most $\sqrt{dB}+d/2$, with $N\le3B$.

## Excluding a second polynomial at the same prime

Use the all-prime inverse estimate on the original word. There is a monic irreducible nontorsion unit polynomial $P$ vanishing at $x$, with degree $d$ and $H=\ln M(P)>0$, such that

~~~math
 H+\frac dn\bigl(\ln(1/g)-\ln\ln(1/g)-O(1)\bigr)\le g+O(g^3).
~~~

Consequently $H=O_\varepsilon((\ln\ln Q/\ln Q)^2)$ and

~~~math
 d\le \left(1-\frac{\varepsilon}{\ln2}+o(1)\right)
           \frac{Q\ln\ln Q}{2(\ln Q)^2}.                              \tag{4}
~~~

Indeed the parenthesis on the left of the inverse bound is at least $(2-o(1))\ln\ln Q$ by (1), and $n=Q/\ln2+O(1)$. Also $1/H=O((\ln Q)^3)$ by the degree-height bound, since $d\le Q$ eventually. [Simultaneous degree and measure bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's height estimate](https://arxiv.org/pdf/1211.3110#page=3)

For a root $\alpha$ of $P$ choose a prime $k\in[1/(8H),1/(6H)]$ with $\mathbb Q(\alpha^k)=\mathbb Q(\alpha)$. There are at most $\log_2 d$ bad primes. At every bad prime each conjugate has a distinct companion whose ratio to it is a root of unity of that prime order. After using any set of distinct bad primes, the manufactured conjugates have ratios to the starting point of orders dividing the product of the primes used. Companions for a new prime are distinct from all those points and from one another by coprimality. Thus the number of points at least doubles at every step. The prime number theorem gives $\gg1/(H\ln(1/H))\gg\ln Q$ candidates under (1). The minimal polynomial $A$ of $\alpha^k$ has degree $d$ and $H_A=kH\in[1/8,1/6]$.

Set

~~~math
 w=\tfrac12(\ln\ln Q-4\ln\ln\ln Q),\quad B=Q/w,\quad
 y=x^k,\quad t=\lceil Q/(kH)\rceil .
~~~

For any $b\le B$, any monic irreducible unit polynomial $F$ of degree $b$ with $F(y)=0\bmod p$ and $H_F<kH$ would have nonzero resultant with $A$, divisible by $p$. The two log measures are bounded. By (3) and (4) its logarithm would be at most

~~~math
    (\sqrt{dB}+d/2)\ln(3B)+O(B)
       \le \big(\sqrt{1-\varepsilon/\ln2}+o(1)\big)Q<Q .
~~~

This excludes every such $F$, including cyclotomics, at this particular prime.

## The binary word at the cutoff

Let $\Lambda_j(y)\subset\mathbb Z^j$ be the kernel of evaluation modulo $p$ at $y$. Some $j\le t$ has $e^w\Lambda_j(y)^*$ weakly stable, meaning its positive-rank sublattices all have covolume at least one. Indeed, if every prefix fails this condition, the last equal pair in the stable filtration gives a primitive polynomial $L$ vanishing at $y$, of degree at most $v_0\le Q/w$, with $Q>(t-2v_0)\ln M(L)+wv_0$ and $v_0>0$. Here $t>2B+2$ and $w>2Q/t$ eventually. If $\ln M(L)\ge Q/t$ the right side exceeds $Q$. Take an irreducible factor of $L$ marked at $y$. Since $y\ne0$ and $M(L)<e^{Q/t}<2$, this factor is, up to sign, a monic unit polynomial with log measure strictly below $Q/t\le kH$. This contradicts the resultant bound. [Filtration and determinant at the last equal pair](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Among the first $m=kt\le Q/H+k$ original positions, each class modulo $k$ starts with a scaled copy of this length-$j$ prefix. The Gaussian Fourier bound and Hölder over any $l$ complete copies bound the sum of the nonconstant Fourier moduli by

~~~math
                  (1-e^{-c\,l e^{-2w}})^{-j}-1 .
~~~

For $l\ge k/2$, (1) gives $l e^{-2w}\gg_\varepsilon(\ln Q)(\ln\ln Q)^2$. As $j\le t=O(Q)$, the displayed bound is smaller than $Q^{-A_0}$ for every fixed $A_0>0$ at all sufficiently large inputs. Fourier inversion gives pointwise accuracy at $m$. This remains true after prescribing up to $\lfloor k/2\rfloor$ arbitrary bits, and with any remaining independent Bernoulli biases in a fixed interval $[\eta,1-\eta]$, $0<\eta\le1/2$. Each prescribed position spoils at most one copy, and the absolute $c$ can be replaced by a positive $c_\eta$. [Interlaced prefix Fourier estimate](interlacing-powers-for-pointwise-mixing-of-ordinary-binary-sums.md#detecting-a-useful-prefix) · [Gaussian mass bound, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

For the reverse estimate, every word at $x$ is the reduction of a word at $\alpha$. The elementary native embedding box gives $\ln |S_i|\le iH+d\ln(6i)$ for $i\ge1$. For clarity, each real or complex conjugate sum lies in a disk of radius $i\max(1,|\alpha_j|)^{i-1}$. In real and imaginary coordinates, lattice boxes of width $1/3$ contain at most one algebraic integer since any nonzero difference has absolute norm at least one. Counting boxes gives the inequality. Thus for $i\le m$ the overhead is $O_\varepsilon(Q\ln\ln Q/\ln Q)$ by (4) and the bound on $1/H$.

In particular $T\ge(Q/2-d\ln(6m))/H$, since $T\le C\le U\le m$. Splitting the word at width $C$ into two blocks of length at most $\lceil C/2\rceil$ gives $p\le |S_{\lceil C/2\rceil}|^2$. It follows that $2T-2<C$. Comparing $m\le Q/H+k$ with the lower bound on $T$ proves (2). More generally, for every integer $b\ge2$, if $T_{1/b}$ first reaches $p^{1/b}$, then

~~~math
 b(T_{1/b}-1)<C\le U\le \frac QH+\frac{1}{6H},\qquad
 bT_{1/b}\ge\frac{Q-bd\ln(6m)}{H}.
~~~

These squeeze $bT_{1/b}$, $C$ and $U$ to one asymptotic width for every $b=o(\ln Q/\ln\ln Q)$ under (1). At a fixed fraction below $Q/H$ the same embedding bound places the fair law on $p^{1-\Omega(1)}$ or fewer residues, so its total variation distance from uniform tends to one. Both sides of this cutoff concern the original binary positions in the prime field.

## The entropy increments and their Eisenstein series

There is a consequence involving only the original finite-group walk. Write $h_j$ for its Shannon entropy in nats, $h_0=0$, and $u_i=h_i-h_{i-1}$ for $i\ge1$. The $u_i$ are nonnegative, decrease, and sum to $Q$. In fact $u_i$ is the mutual information between the first bit and the endpoint at width $i$. Conditioning on that bit leaves a scaled copy of the width-$(i-1)$ distribution. The next independent summand can only decrease this information. The entropy tends to $Q$ since repeated complete periods kill every nonconstant Fourier coefficient. [Entropy increments of the binary walk](one-residue-of-the-eisenstein-period-measures-fair-binary-entropy.md#entropy-as-a-mixture-of-linear-functions)

Set $N_0=2T$ and $e_Q=\ln\ln Q/\ln Q$. Under (1) the probability distribution $i\mapsto u_i/Q$ differs in total variation by $O_\varepsilon(e_Q)$ from the uniform measure on $\{1,\ldots,N_0\}$. To see this, first use $\{1,\ldots,m\}$. The sum of the positive discrepancies within that interval equals $\max_{0\le i\le m}(h_i/Q-i/m)$ by monotonicity of $u_i$. The box bound above makes this $O_\varepsilon(e_Q)$, since $mH\le Q+1/6$. The remaining mass is $(Q-h_m)/Q\le\ln(1+1/Q)/Q$ by the pointwise estimate. Finally $|N_0-m|/m=O_\varepsilon(e_Q)$ by the preceding bounds. This controls every subset of widths, including sets chosen from the observed walk.

For example, form a Lambert series weighting the individual entropy increments,

~~~math
 \mathcal L(q)=\sum_{\substack{i\ge1\\31\nmid i}}
                         u_i\,\frac{iq^i}{1-q^i},\qquad |q|<1.
~~~

Replacing $u_i$ by $Q/N_0$ through $N_0$ and zero afterwards gives a truncation of the positive part of the level-31 weight-two Eisenstein series. For $q=e^{2\pi iz}$ the error of this replacement, multiplied by $2\pi\operatorname{Im}(z)/Q$, is $O_\varepsilon(e_Q)$ on the whole upper half-plane, since $v/(e^v-1)\le1$ for $v>0$. In particular the actual finite-group series has the uniform radial profile

~~~math
 \frac{t}{QN_0}\mathcal L(e^{-t/N_0})=
       \frac{30}{31}\int_0^1\frac{tu}{e^{tu}-1}\,du
            +O_\varepsilon(e_Q+N_0^{-1}),\qquad t>0 .
~~~

The Riemann-sum error is uniform in $t$ because the kernel decreases from one and stays nonnegative. The same estimate applies to the terms divisible by 31. Here the scale $N_0$ is determined by counting distinct residues. The profile gives its shape even when $Q/N_0$ tends to zero.
