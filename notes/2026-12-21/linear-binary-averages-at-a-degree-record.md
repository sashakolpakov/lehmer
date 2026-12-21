# Linear binary averages at a degree record

## A finite width at which the degree term survives

Let $H_j$ be the least positive log Mahler measure of a nontorsion algebraic unit of degree at most $j$, with value infinity for the empty set. Take a sequence of **strict degree records**. Thus $\alpha$ has degree $d$, minimal polynomial $P$ and

~~~math
                H=\ln M(P)=H_d\lt H_{d-1},\qquad H\to0 .
~~~

Fix $A\ge8$ and use the bit length

~~~math
              X=d\ln d,\qquad n=\lceil A X/H\rceil .
~~~

At any $n$-bit prime $p$ where $P(x)=0\bmod p$, let $Y$ be the number of ordinary binary sums on the first $n$ powers of $x$. Write $Z_r$ for the [binary average cost](a-quadratic-gain-for-a-binary-subset-sum-average-at-every-prime.md#two-counts-with-ordinary-binary-digits) using **all** $n$ starting positions and binary words of length $r$. Explicitly, for $s=1/4$,

~~~math
 Z_r=\ln\frac p{\#\{u:2^{-r}\sum_{\epsilon\in\{0,1\}^r}
        \sum_{i\lt n}\phi(ux^i f_\epsilon(x)/p)\ge sn\}},
 \quad
 f_\epsilon(x)=\sum_{j\lt r}\epsilon_jx^j,\qquad
 \phi(y)=1-4\|y\| .
~~~

The positions start at zero and distances are in turns. For a monic polynomial $F$ write $T_F(m)$ for the Euclidean volume of its first $m$ coefficient shifts and $E_F(m)=\ln T_F(m)-m\ln M(F)$.

**Theorem.** Uniformly over the above reductions and integers $n/2\le r\le n$,

~~~math
       \boxed{\displaystyle
           Z_r=(sn+r)H+\tfrac12 X+E_P(n)+o(X).}                      \tag{1}
~~~

There are $2^{n-o(n)}$ such primes with a reduction of order greater than $p^{1/3}$. The finite shift excess satisfies

~~~math
 \boxed{\displaystyle
       \left(\frac1{3(2/3)^{2/3}}-o(1)\right)
                    H^{-1/3}\ln(1/H)
       \ \le\ \frac{2E_P(n)}d
       \ \le\ \ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|+o(\ln d).}      \tag{2}
~~~

The left side will follow by putting the prime powers at different finite widths in the same circle integral. This locates the forced excess at the displayed $n$, independently of the separation of individual conjugates.

Assume in addition that the next degrees obey

~~~math
                        H_{\lfloor X\rfloor}\ge H/2 .                \tag{3}
~~~

Then with $p_{\max}$ the largest probability of an ordinary sum of $n$ independent fair bits, both in the prime cycle and at $\alpha$,

~~~math
           \boxed{\displaystyle
        -\ln p_{\max}=nH+E_P(n)+o(X),\qquad
                \ln Y=nH+E_P(n)+o(X).}                             \tag{4}
~~~

In particular at $r=\lceil3n/4\rceil$ the difference $Z_r-\ln Y$ is $(1/2+o(1))X$. At two other lengths $2(Z_n-Z_{\lceil n/2\rceil})=nH+o(X)$. Both the degree term and the measure term can therefore be read to relative error $o(1)$ at this single bit length.

If uniform exponential growth fails then [the reduction to small units](one-return-probability-determines-the-scale-of-every-band-energy.md#a-finite-statement) supplies records with $H\to0$. Infinitely many must satisfy (3). Otherwise one could iterate from any sufficiently late strict record, taking the first degree with measure below half the current one. The new log degree is at most the old log degree plus its logarithm, hence grows at most quadratically in the number of steps. The measures would decay geometrically, contradicting [Dobrowolski's lower bound](https://arxiv.org/pdf/1211.3110#page=2).

For instance, put $h=H(\ln d/\ln\ln d)^3$. At bounded $h$, (2) gives

~~~math
        (9/(4h))^{1/3}-o(1)\le 2E_P(n)/X\le1+o(1).
~~~

If $h\to9/4$, condition (3) holds by the [degree bound with this coefficient](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Such records would force $\ln Y=nH+X/2+o(X)$ and $Z_r=(sn+r)H+X+o(X)$. These conclusions do not preclude the records.

## Determinants and reductions at this width

Every positive power of $\alpha$ has degree $d$. If the degree drops to $d/b$ at power $j$, take the relative norm to $\mathbb Q(\alpha^j)$. It is a nontorsion unit since its $`j`$th power is $\alpha^{jb}$. Its log measure is at most $H$, by taking positive parts of sums of log radii on the fibers of embeddings. This contradicts the strict record.

We have $d\to\infty$ by finiteness at bounded degree and $H\gg(\ln d)^{-3}$ by the degree bound, so $\ln n\sim\ln d$. Every reduction preserves the partition of the ordinary binary words by equal reading. Indeed a nonzero signed difference has absolute norm at most $n^d e^{nH}=\exp(O_A(X))<p$. In particular the order is at least $n$.

For a monic integral polynomial $R$ of degree $b$ with distinct roots and unit constant term, the [remainder Gram determinant identity](../2026-12-19/gram-correlations-of-distinct-powers-at-one-minimum.md#the-order-index-and-the-angles-between-rotated-row-spaces) gives, by Hadamard on the embedding rows of length $m+b$,

~~~math
  0\le E_R(m)\le
        \tfrac b2\ln(m+b)+(b-1)\ln M(R)-\tfrac12\ln|\mathop{\mathrm{disc}}R| .
                                                                         \tag{5}
~~~

This gives the upper side of (2). For arbitrary monic integral $R$, $E_R$ is nonnegative, nondecreasing and concave by Jensen on each orthogonalized shift and shifting the preceding trial. We use [the comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) in particular to get

~~~math
                          E_P(m)=E_P(n)+o(X)
                              \qquad(m\asymp n).                      \tag{6}
~~~

Indeed the comparison costs $O(d+(E_P(n)+d)/\ln(n/d))$ at bounded width ratios.

For existence of the primes let $K=\mathbb Q(\alpha)$, with absolute field discriminant $D_K$. Hadamard gives $\ln D_K\le d\ln d+2dH$. Apply [Thorner and Zaman, Theorem 1.1 and equations (1.4), (1.7)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension $K/K$ at $U=2^n$ and $U/2$. The relative error is $o(1)$ since $\ln U/\ln(D_K d^d)\to\infty$. The main term at $U$ is at least $2^{n-o(n)}$ by (1.7). The term at $U/2$ is bounded by a fixed smaller fraction of this main term, including with an exceptional zero $\beta$. Indeed in the subtraction case the main term is $`\int_\beta^1 U^z\,dz/z`$, with $\beta\ge1/2$, so the ratio is at most $2^{-1/2}$. For $`\mathop{\mathrm{Li}}(U)`$ or a sum of positive logarithmic integrals this follows from their usual asymptotic at $U^z$ uniformly on $[1/2,1]$. There are at most $O(d\sqrt U)$ prime ideals of higher residue degree in the dyad and at most $d$ degree-one ideals per rational prime. Finally primes with a reduction of order at most $U^{1/3}$ divide the product of the absolute norms of $\alpha^i-1$ for $1\le i\le U^{1/3}$. Its logarithm is $O(d U^{1/3}+H U^{2/3})$. Removing all these primes preserves the asserted count.

## A lower bound for the finite excess

Use the [circle density formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). Write $V(y)=-\ln|2\sin(\pi y)|$, $`\mathcal B(\mu,\nu)=\int(V*\mu)\,d\nu`$, $\mathcal E(\nu)=\mathcal B(\nu,\nu)$, and let $\mu_R$ be the sum over roots of the Poisson probabilities at their arguments of radius $\exp(-|\ln|z||)$, allowing point masses. For a monic unit polynomial $R$ of degree $b$ at width $m\gg b$ with $m/b$ sufficiently large, a density $\nu_R$ of mass $b$ and cap $m+b$ maximizes

~~~math
   \mathcal B(\mu_R,\nu)-\tfrac12\mathcal E(\nu)
~~~

among nonnegative densities with these constraints. For some $\delta_R\ge0$,

~~~math
 \begin{aligned}
    V*\nu_R&\le V*\mu_R+\delta_R,

    \\ E_R(m)&\le
    \mathcal B(\mu_R,\nu_R)-\tfrac12\mathcal E(\nu_R)
       =m\delta_R+\tfrac12\mathcal E(\nu_R)
       \le E_R(m)+b/2 .
 \end{aligned}                                                       \tag{7}
~~~

Also $m\delta_R\ll(E_R(m)+b)/\ln(m/b)$ by [the saturated interval estimate (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). This follows for boundary roots as well by the limiting argument in the density formula. For coprime monic unit polynomials $R,S$ with respective degrees $b,c$ and log measures $H_R,H_S$, folding each root into the closed disk gives

~~~math
       \mathcal B(\mu_R,\mu_S)\le cH_R+bH_S-\ln|\mathop{\mathrm{Res}}(R,S)|.
                                                                         \tag{8}
~~~

Indeed the folded distance $|1-x_z\overline{x_w}|$ with $x_z=z/\max(1,|z|)^2$ is at least $|z-w|/(\max(1,|z|)\max(1,|w|))$.

Take $j=1$ and the primes $j\le C H^{-2/3}\ln(1/H)$ for a sufficiently large fixed $C$. The polynomials $P_j$ of $\alpha^j$ have degree $d$, are pairwise coprime by their different heights, and satisfy $P_j\equiv P\bmod j$ at prime $j$ by Frobenius. Hence $`|\mathop{\mathrm{Res}}(P,P_j)|\ge j^d`$ at those primes.

**Use the width $m_j=\lfloor n/j\rfloor-d$ at $P_j$.** In particular $m_j/d\to\infty$ uniformly. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) has a single nonconstant layer here, so

~~~math
          E_{P_j}(m_j)\le E_P(n)+djH,\qquad
          \delta_{P_j}=o(jH)
~~~

by (5), (7), the saturated interval estimate and $X/n=O(H)$. Let $\nu_j$ be the corresponding optimizers. Equation (7) bounds each $\mathcal E(\nu_j)/d$ by $2E_P(n)/d+O(1)$. Applying the two pointwise potential comparisons, then (8), gives for $i\ne j$

~~~math
        \mathcal B(\nu_i,\nu_j)
          \le (1+o(1))d(i+j)H-\ln|\mathop{\mathrm{Res}}(P_i,P_j)|.
~~~

For nonnegative real weights $l$ at one and $b_q$ at the primes, write $W=l+\sum b_q$, $U=l+\sum q b_q$, $S=l^2+\sum b_q^2$. Positivity of the energy of the weighted sum of the densities now gives

~~~math
  (2E_P(n)/d+O(1))S
         \ge 2l\sum b_q\ln q-2(1+o(1))H WU .                          \tag{9}
~~~

This is [the weighted discriminant inequality (3) and optimization (4)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) at parameter $\beta=0$, with the finite excess in place of the discriminant defect. More explicitly take $T=1/H$, $L=\ln T$, $Y_0=T^{2/3} L$, $R=\ln Y_0$, $D=T^{1/3}L/(3(2/3)^{2/3})$, $l=R/D$, $b_q=(R/Y_0)f(q/Y_0)$ with the compactly supported density $f$ there for $\beta=0$. The prime number estimates there give $W=1+o(1)$ and $U=O(Y_0)$, so the extra error in (9) is $o(HY_0)=o(DS)$. The cited optimization gives the lower side of (2).

## Removing the cyclotomic part at the required scale

We give the adaptation of [the common density argument for cyclotomic factors](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides). No minimality of the binary support is assumed. For any product $D$ of cyclotomic polynomials, allowing multiplicities, suppose

~~~math
          b=\deg D=O(X),\qquad E_D(n)=O(X).
~~~

We claim for $m\asymp n$ that

~~~math
                         E_{PD}(m)\ge E_P(m)-o(X).                    \tag{10}
~~~

Take the density $\nu=\nu_P$ of (7) at $m$, with $\delta_P=O(H)$. We need a lower bound on $\mathcal B(\nu,\mu_D)$. Let $Q=H^{-1/4}$ and use the primes $Q\le q\le 2Q$, numbering $t\to\infty$. Write $\rho_q$ for the pushforward of $\nu$ by multiplication by $q$ in turns. It has mass $d$ and cap $m+d$. Summing the potential comparison over all preimages gives

~~~math
                  V*\rho_q\le V*\mu_{P_q}+q\delta_P ,
~~~

since $\sum_{j<q}V((y+j)/q)=V(y)$. Testing the variational bound (7) for $P_q$ at this same $m$ with $\rho_q$, and applying (5), gives

~~~math
 \tfrac12\mathcal E(\rho_q)
             \le E_{P_q}(m)+d/2+dq\delta_P=O(X).
~~~

For distinct $q,q'$ use the two pointwise comparisons and (8) to bound the mixed energy above by $O(d QH)$. Hence

~~~math
                    \mathcal E(t^{-1}\sum_q\rho_q)
                           \ll X/t+dQH=o(X).                          \tag{11}
~~~

Write $D=\prod_l\Phi_l^{a_l}$, and put $`D'_q=\prod_l\Phi_l^{a_{ql}}`$. Then $D$ divides $`D(T^q)D'_q(T^q)`$, and $`\deg D'_q\le b/(q-1)`$. As in [the cyclotomic layer calculation](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part), all $q-2$ interior layers under powering equal $`D'_q`$, since all but at most one preimage of a primitive root of order $l$ have order $ql$. Thus interleaving gives

~~~math
                    (q-2)E_{D'_q}(n)\le E_D(2qn)\ll X.
~~~

For the last inequality use the width comparison (8) linked above, since $n/b\gg1/H$ and $\ln q=O(\ln(1/H))$. Constant polynomials have zero excess.

The cyclotomic quotient $`D(T^q)D'_q(T^q)/D(T)`$ has degree $O(qb)$ and is coprime to $P$. Its pairing with $\nu$ is at most $O(qb(H+\delta_P))$ by (7) and (8). This gives

~~~math
  \mathcal B(\nu,\mu_D)\ge
         \mathcal B(\rho_q,\mu_D)+\mathcal B(\rho_q,\mu_{D'_q})
                                    -O(QbH).
~~~

On the right replace each root measure by its optimizer at $n$. By (7) this lowers the resulting lower bound by at most $O(dX/n)$ in total, since both potential errors are $O(X/n)$. Average over $q$. For the first pairing use (11) and Cauchy–Schwarz with $\mathcal E(\nu_D)=O(X)$. For the second use $\mathcal E(\rho_q)=O(X)$ and $\mathcal E(\nu_{D'_q})=O(X/q)$. Since $QbH+dX/n=o(X)$ this proves $\mathcal B(\nu,\mu_D)\ge-o(X)$. The density $\nu+b$ is admissible for $PD$ at $m$, and the constant pairs to zero with every measure. This gives (10) by (7) when $b=o(X)$, which is automatic by the [disjoint block bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) $E_D(n)\ge(b/2)\ln\lfloor(n+b)/b\rfloor$ for $b>0$.

## A common cost for intervals and larger masks

Use $C_v(I)$ for the [lattice cost](the-lattice-cost-of-a-binary-subset-sum-average.md#a-two-sided-variational-estimate) at the given prime, and abbreviate the initial interval of length $w$ by $w$. We need two thresholds,

~~~math
             v_*=\tfrac12\ln(2n)+2,\qquad v_0=\sqrt H .
~~~

At either threshold every row of a minimizing lattice on $I\subseteq[0,2n)$ vanishes at $\alpha$. To see this, use the [nesting of the greatest-rank minimizers](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). All shifts fitting in $[0,4n)$ of the row on $[0,2n)$ belong to that larger minimizer. Its log covolume is $O_A(X)$ by using the fitting shifts of $P$ as trial and (5). Add the lattice of all those shifts, itself of log covolume $O_A(X)$. The sum has log covolume $O_A(X)$ by the lattice determinant inequality, since the intersection is integral. If the row were nonzero modulo $P$, its first $d$ shifts would span the remainder space over the rationals by irreducibility. The sum would have full rank in the prime kernel and hence determinant at least $p$, impossible since $X=o(n)$. This proves the assertion. The same cost is therefore obtained in characteristic zero.

In particular appending a site at either end increases the minimum cost by at least $H$. For an active new site, intersect the new minimizer with the old coordinate space. The rank-one quotient has length at least $e^H$ by Jensen on the orthogonal residual, which is divisible by $P$ and retains a nonzero integer extreme coefficient. For a site at the left end shift the exponents to begin at zero. An inactive site costs $v\ge H$. This applies even to masks with gaps.

We prove

~~~math
              C_v(w)=wH+dv+E_P(n)+o(X)                               \tag{12}
~~~

for $`v=v_*`$ and $n/2\le w\le n$, and for $v=v_0$, $w=n$ under (3). The trial using all fitting multiples of $P$ gives

~~~math
              C_v(j)\le jH+(v-H)d+E_P(j-d)
                                        \qquad(d\le j\le 2n).        \tag{13}
~~~

It suffices to prove a lower bound at one width $3w/4\le j<w$ since the increment is at least $H$. Throughout this range the codimension $k_j$ of the greatest-rank minimizer is $O_A(X/v)=o(n)$ by (13). Thus the minimizers are nonzero. Their codimensions are nonincreasing by nesting both a copy and a unit shift at the next width. There is therefore some $j$ in this range with $k_j=k_{j+1}$. The [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) yields a primitive integral polynomial $G$ of degree $k=k_j$, with nonzero ends, such that the minimizing lattice consists of its fitting multiples. Here saturation follows from using the native kernel, which is torsion free in the quotient. Jensen gives $\ln M(G)\le C_v(j)/(j-k)=O_A(H)=o(1)$, so $G$ is monic after a sign change, with unit constant term. We have $P\mid G$ and

~~~math
   (v-H)(k-d)+(j-k)(\ln M(G)-H)+E_G(j-k)\le E_P(j-d).                \tag{14}
~~~

In the case $`v=v_*`$ this forces $k-d<d$ by (5) and $`v_*-H>\tfrac12\ln n+H`$. A nontorsion factor of $G/P$ would have log measure at least $H$ by the degree record. Its term $(j-k)H$ alone exceeds $E_P(j-d)\le (1/2+o(1))X$, since $j\ge3n/8$ and $A\ge8$.

For $v=v_0$ the disjoint block estimate gives

~~~math
    \tfrac k2\ln\lfloor j/k\rfloor\le\ln T_G(j-k)\le C_v(j)=O_A(X).
~~~

Since $k=o(n)$ this gives $k=o(X)$. A nontorsion factor of $G/P$ would have log measure at least $H/2$ by (3), again impossible in (14).

Thus $G=PD$ for a cyclotomic product $D$ of degree $O(X)$. By (14) and subadditivity $E_G(n)=O_A(X)$. The [cyclotomic removal estimate (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) gives $E_D(n)=O_A(X)$. Apply (10) at $m=j-k$ and then (6). This proves the lower bound in (12) since $k\ge d$ and $v\ge H$.

## Returning to the two finite counts

Use [the variational formula (1)](the-lattice-cost-of-a-binary-subset-sum-average.md#a-two-sided-variational-estimate) with $K=6$. Its additive errors are $o(X)$ because $n/X=O((\ln n)^3)$. Put $t=\tfrac12\ln r$. In the lower bound we may increase the parameter from $v=t-O(\ln\ln n)$ to $`v_*`$ at cost $o(X)$ on any single interval of length $r$. Indeed (13) at $v$ bounds the codimension by $O_A(X/v)=O_A(d)$, so testing that lattice at $`v_*`$ costs only $O_A(d\ln\ln n)$. Nesting, divisibility and the increment argument used for $`v_*`$ apply unchanged at $v$.

Every set of $\lceil sn\rceil$ distinct starts includes a window of length $r$, and its union of windows has at least $r+\lceil sn\rceil-1$ sites. Start at the first window and add the remaining sites in increasing order. Equation (12) and the increment bound give the lower side of (1). For its upper side take consecutive starts, giving a single interval of exactly this size. Apply (13) at $t+O(\ln\ln n)$ and use (6). This proves (1).

For (4) apply [the scalar estimate (3) on an arbitrary list](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $h_0=\lfloor1/H\rfloor$. Its threshold condition $v_0\le h_0^{-1/2}$ holds. Fourier inversion for fair bits bounds the peak by the integral over uniform $u$ of $\prod_{i<n}|\cos(\pi ux^i/p)|$. Since $|\cos(\pi y)|\le \exp(-(1-\cos(2\pi y))/4)$, the cited estimate at parameter $(\ln h_0)^{-6}$ gives

~~~math
     -\ln p_{\max}\ge(1-o(1)) C_{v_0}(n)=nH+E_P(n)+o(X).
~~~

For the reverse bound, project the binary cube orthogonally off the fitting multiples of $P$ at $n$. The projected lattice has covolume $1/T_P(n-d)$ by basis completion. Adding the cell from the first $d$ projected columns to each projected word gives disjoint interiors for distinct readings. These translates lie in the projection of $[0,2]^n$, whose volume is at most $\binom nd^{1/2}2^d$ by the zonotope volume formula and Cauchy–Binet on the orthonormal rows. Its logarithm is $O(d\ln(2n/d))=o(X)$. Consequently

~~~math
               -\ln p_{\max}\le\ln Y\le\ln T_P(n-d)+o(X)
                                      =nH+E_P(n)+o(X).
~~~

The binary partitions agree by the norm bound, completing (4).
