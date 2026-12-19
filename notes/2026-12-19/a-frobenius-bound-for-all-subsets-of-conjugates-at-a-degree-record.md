# A Frobenius bound for all subsets of conjugates at a degree record

The [one-prime experiment](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#a-finite-experiment) selects units whose degrees are unchanged at **every** positive power. For these units we can apply one weighted determinant to all the local Frobenius operators in a prime interval. This gives a lower bound for the surviving log measure from the concentration of **any** subset of conjugates under these operators. The [relative discriminant estimate](#the-relative-discriminant-can-replace-the-degree) gives a gain from nonabelian subfields, including ones that are not normal over the rationals. In particular a dihedral normal closure gives an unconditional lower bound (6) with a factor linear in the subfield degree.

## The lower bound

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ such that $\deg(\alpha^m)=d$ for all positive integers $m$. Write $H=\ln M(\alpha)$ and let $\Omega$ be its set of conjugates. Take $J$ sufficiently large with $d\le 2^J$.

For each rational prime $p$, choose a prime above it in the normal closure with inertia group $I_p$ and arithmetic Frobenius lift $\sigma_p$. With $g$ uniform in the Galois group and $i$ independently uniform in $I_p$, define

~~~math
         T_{p,l}(x,y)=\Pr(g\sigma_p^l i g^{-1}x=y)
             \qquad(x,y\in\Omega,\ l\ge1).
~~~

This is doubly stochastic and independent of choices. It includes ramified primes. It acts on functions by multiplication on the left of a column vector. The [individual transition estimate](../../research/lehmer-mahler-measure/local-frobenius-spectra-of-every-small-mahler-unit.md#valuation-at-a-possible-frobenius-image) will be used below.

**Theorem 1.** Fix a positive integer $f$. Choose $2^{-J}\le\delta\le1$ and put

~~~math
       Q=\frac{C J^2}{\delta\ln J},\qquad
          \mathcal P=\{p\in[Q,4Q]:p\text{ prime}\},
~~~

where $C$ is a sufficiently large absolute constant. For any nonempty $S\subseteq\Omega$ of size $s$,

~~~math
 \boxed{\displaystyle
    \frac{1}{|\mathcal P|}\sum_{p\in\mathcal P}
        \max_{1\le l\le f}\frac{\|T_{p,l}1_S\|_2^2}{s}\ge\delta
       \quad\Longrightarrow\quad
   H\gg_f \frac ds\,\delta^{f+2}
                  \frac{(\ln J)^{f+2}}{J^{2f+1}} .}                   \tag{1}
~~~

For a single prime and power the fraction on the left is a probability. Take a uniform point of $S$, apply the inverse of one random permutation from the definition of $T_{p,l}$, and then an independent forward permutation. The probability of landing back in $S$ is exactly that fraction.

At $f=1$ the gain over $(\ln J/J)^3$ is $(d/s)\delta^3$. The full set gives the ordinary lower bound. More generally one may replace $1_S$ in the numerator by any nonzero complex vector $a$, replace $s$ in the denominator by $`\|a\|_2^2`$ and use $`s=\|a\|_1^2/\|a\|_2^2`$ on the right.

### Application to the coefficient ratios

At the [lower endpoint of the digit experiment](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#the-total-cost-of-switching-minimizers) use $n=8^J$, $a_0=4^J$ and any minimizing lift $\alpha$. Its degree is $d\le2^J$, and it [strictly improves on all smaller degrees](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#every-degree-is-a-strict-record), giving the required power condition. With the notation of that experiment, $I_{a_0}=nH+O(d\ln n)$. The case $S=\Omega$ of (1) gives $H\gg(\ln J/J)^3$, so $I_{a_0}/n=(1+o(1))H$.

The [finite coefficient ratios](a-tauberian-bound-for-the-coefficient-ratios-of-one-prime-cycle.md#constructing-the-coefficients) satisfy $p_{J,r}\ge I_{a_0}/n$ at every index $r$, by differentiating their exponential factor and using positivity. Consequently (1) bounds all these ratios from below by the same expression, up to a fixed factor. If for a fixed $f$ along an unbounded sequence of $J$ there are such sets with

~~~math
             \frac ds\,\delta^{f+2}\gg_f
                          \frac{J^{2f+1}}{(\ln J)^{f+2}},
~~~

the [limit of the endpoint rates](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#comparing-each-endpoint-with-its-limiting-value) gives uniform exponential growth of ordinary subset sums at all sufficiently large primes. We do not know that such concentration occurs.

## A simultaneous inequality for arbitrary vectors

Choose finitely many distinct primes $p$, an exponent $l_p\ge1$ at each, and put $q_p=p^{l_p}$. For nonnegative vectors $a,b_p$ on $\Omega$, with $`\|a\|_2=1`$, put

~~~math
   N=\|a\|_1+\sum_p\|b_p\|_1,\qquad
   U=1+\sum_p\|b_p\|_2^2,\qquad
   W=\|a\|_1+\sum_p q_p\|b_p\|_1 .
~~~

Then

~~~math
        \boxed{\displaystyle
  \sum_p(\ln p)\langle b_p,T_{p,l_p}a\rangle
            \le \frac U2\ln(N^2/U)+U+\frac{H}{d}NW .}                 \tag{2}
~~~

The entropy term allows the estimate to use $`\|a\|_1`$ even when many small coordinates are present.

To prove this take a node $y$ of weight $a(y)$ for each $y\in\Omega$ and nodes $x^{q_p}$ of weights $b_p(x)$ for $x\in\Omega$. The nodes are distinct within each power by assumption, and across different powers by their positive absolute logarithmic heights $H/d$ and $q_pH/d$. Discard zero weights. Denote the nodes and weights by $z_j,w_j$. In the normal closure $L$ put

~~~math
             D_{jk}=[L:\mathbb Q]^{-1}
                        \ln|N_{L/\mathbb Q}(z_j-z_k)|
                                      \qquad(j\ne k).
~~~

These are nonnegative since the differences are nonzero algebraic integers. For $z_j=x^{q_p}$ and $z_k=y$ the individual transition estimate gives $D_{jk}\ge(\ln p)T_{p,l_p}(x,y)$. Indeed at the chosen place the possible images of $x$ under $\sigma_p^{l_p}i$ are equally likely among $e_x$ roots, where $e_x$ is the ramification index of the local field generated by $x$. They have the same ramification index and residue $\bar x^{q_p}$. Subtracting the Teichmüller lift of that residue shows that $x^{q_p}$ differs from each possible image by an element of valuation at least $1/e_x$, with $v_p(p)=1$. Averaging the valuation over Galois translates gives the claim.

Take integer multiplicities $m_j=\lfloor A w_j\rfloor$ and $D=\sum m_j$, with $A$ tending to infinity. At every embedding form the confluent Vandermonde of size $D$ using orders $0\le r<m_j$ at node $z_j$, with entries $\binom{h}{r}z_j^{h-r}$ in columns $0\le h<D$ and zeros when $h<r$. The determinant up to sign is the product of the differences to powers $m_jm_k$ for $j<k$, by coalescing ordinary Vandermonde nodes. Its mean log modulus over embeddings is $\sum_{j<k}m_jm_k D_{jk}$.

The row norm is at most $\sqrt D\binom Dr\max(1,|z_j|)^D$ at each embedding. For $r\ge1$ use $\binom Dr\le(\mathrm e D/r)^r$. Hadamard's inequality, averaging and dividing by $A^2$, give in the limit

~~~math
 \begin{aligned}
   \sum_{j\lt k}w_jw_k D_{jk}
      &\le \sum_j\int_0^{w_j} t\ln(\mathrm e N/t)\,dt
                        +\frac Hd NW
      \\ &=\frac12\sum_j w_j^2\ln(N/w_j)+\frac34 U+\frac Hd NW .
 \end{aligned}
~~~

The integral is a Riemann sum limit since $t\ln t$ extends continuously at zero. The $\sqrt D$ terms cost $O(D\ln D)=o(A^2)$, and the average of $\ln^+|z_j|$ over embeddings is precisely the height used above. Jensen with weights $w_j^2/U$ bounds the sum of weighted logs by $U\ln(N^2/U)$. Keeping just the central versus powered pairs on the left proves (2).

## Optimizing the powered rows

Take $\mathcal P$ as in Theorem 1, choose arbitrary $q_p=p^{l_p}$ and let $R=\max q_p$. Normalize the vector $a$ to Euclidean norm one. We may use $|a|$ since the entries of each $T_{p,l_p}$ are nonnegative. For $`s=\|a\|_1^2`$ and every $\ln(3sQ)\le L_0\le Q$,

~~~math
 \boxed{\displaystyle
   \sum_{p\in\mathcal P}(\ln p)^2 \|T_{p,l_p}a\|_2^2
         \ll L_0^2+\frac{sH}{d}\frac{RQ^2}{L_0}.}                     \tag{3}
~~~

Write $Z$ for the left side with nonnegative input. In (2) take

~~~math
         b_p=\frac{\ln p}{A_0 L_0}T_{p,l_p}a
~~~

with $A_0\ge1$ a sufficiently large absolute constant. The [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) give $\sum_{\mathcal P}\ln p\asymp Q$. Hence $N\ll\sqrt s Q/L_0$, $W\ll\sqrt s RQ/L_0$ and $U=1+Z/(A_0 L_0)^2$. In particular $\ln(N^2/U)\ll L_0$ with a constant independent of $A_0$. Thus

~~~math
       \frac{Z}{A_0 L_0}
           \le C_0\left(L_0+\frac{Z}{A_0^2 L_0}
                                  +\frac{sH}{d}\frac{RQ^2}{L_0^2}\right).
~~~

Take $A_0>2C_0$ to obtain (3).

In (1) choose the maximizing power separately for each prime. Then $R\le(4Q)^f$ and $Z\gg\delta Q\ln Q$. In the prescribed range of $\delta$ we may take $L_0=3J$ for all sufficiently large $J$, since $s\le d\le2^J$ and $Q\le C J^2 2^J/\ln J$. Since $\delta Q\ln Q\ge C J^2$, we may take $C$ large enough to absorb the $L_0^2$ term. This yields

~~~math
           H\gg_f\frac ds\,\frac{\delta L_0\ln Q}{Q^{f+1}} .
~~~

Substitute $L_0=3J$ and $Q=CJ^2/(\delta\ln J)$, using $\ln Q\ge\ln J$, to prove (1).

## The relative discriminant can replace the degree

For any subfield $E$ of $K=\mathbb Q(\alpha)$ put $b=[E:\mathbb Q]$, $m=d/b$. Let $P_E$ be the monic minimal polynomial of $\alpha$ over $E$. Define

~~~math
       D_E=|N_{E/\mathbb Q}(\mathrm{disc}(P_E))|^{1/d},
                  \qquad B_E=1+\max(0,\ln(m/D_E)).
~~~

Use vectors on the $b$ embeddings of $E$, with $T_{p,l}^{E}$ defined by the same averaging as before on this set. Take a unit vector $v$ and put $`u=\|v\|_1^2`$.

**Theorem 2.** Choose $0<\delta\le1$ and a sufficiently large real number $Y$ with $Y\ge B_E+\ln(u/\delta)$. Put $Q=C Y^2/(\delta\ln Y)$ and use the primes of $[Q,4Q]$. For every positive integer $f$,

~~~math
 \boxed{\displaystyle
    \frac{1}{|\mathcal P|}\sum_{p\in\mathcal P}
        \max_{1\le l\le f}\|T_{p,l}^{E}v\|_2^2\ge\delta
       \quad\Longrightarrow\quad
   H\gg_f \frac bu\,\delta^{f+2}
                  \frac{(\ln Y)^{f+2}}{Y^{2f+1}} .}                   \tag{4}
~~~

There is **no** hypothesis relating $\ln d$ to $Y$. Here $C$ is a sufficiently large absolute constant. In particular the input may be a single embedding of $E$, with $u=1$. The special case $E=\mathbb Q$ gives a bound in terms of the ordinary polynomial discriminant, as in the [weighted resultant estimate (2)](../2026-12-14/a-weighted-resultant-bound-across-auxiliary-primes.md#energy-between-powers-of-the-conjugates).

Lift each vector on embeddings of $E$ to the vector on $\Omega$ constant on each restriction fiber with entries divided by $\sqrt m$. This is an isometry in Euclidean norm and intertwines $T_{p,l}^{E}$ with $T_{p,l}$ by restriction of the random permutations. Decomposition and inertia map onto their counterparts in the normal subextension by local Galois theory.

Use (2) with every vector lifted this way. We can **subtract** $(U/2)\ln D_E$ from its right hand side. To see this, at any power $q$ used, the nodes within one fiber give the roots of the corresponding embedded polynomial of $\alpha^q$ over $E$, of degree $m$ since $E(\alpha^q)=K$. The sum of $D_{jk}$ over distinct unordered pairs in that fiber is

~~~math
     \frac1{2b}\ln|N_{E/\mathbb Q}(\mathrm{disc}(P_{E,q}))|
           \ge \frac m2\ln D_E ,
~~~

where $P_{E,q}$ denotes this relative minimal polynomial before embedding. Indeed averaging over the normal closure averages equally over the $b$ embeddings. The discriminant inequality follows by expressing $1,\alpha^q,\ldots,\alpha^{(m-1)q}$ in the basis $1,\alpha,\ldots,\alpha^{m-1}$ over $E$. The transition determinant is a nonzero algebraic integer by monic division, and its square multiplies the discriminant. Thus a fiber with original weight $w$ on the embedding, lifted to weight $w/\sqrt m$ on its nodes, contributes at least $(w^2/2)\ln D_E$. These within-power terms are disjoint from the terms used on the left in (2). Summing proves the subtraction.

Take $a$ the lift of $|v|$ and $b_p$ as for (3), now with $L_0=6Y$. All these vectors are constant on fibers. We have $s=mu$ and $`N\ll\sqrt{mu}\,Q/L_0`$. Hence

~~~math
          \ln(N^2/(U D_E))\le \ln(m/D_E)+\ln u+2\ln Q+O(1)
                                \le C_1Y
~~~

since $\ln u+\ln(1/\delta)\le Y$. Thus the subtracted estimate gives (3) with $s/d=u/b$ and the stated $L_0$, regardless of the size of $m$. Taking the maximizing power separately at each prime and absorbing $L_0^2$ gives (4).

## Subfields with small conjugacy classes after powering

Here is an unconditional source of concentration. Let $E\subseteq K=\mathbb Q(\alpha)$ be any subfield, $b=[E:\mathbb Q]$, and let $G_E$ be the Galois group of its normal closure over the rationals. For positive integers $f,r$ assume

~~~math
          \forall g\in G_E\quad \exists l\in\{1,\ldots,f\}
             \quad |\{h g^l h^{-1}:h\in G_E\}|\le r .                 \tag{5}
~~~

If $H\le1$, then uniformly over all such subfields, with $`Y_*=B_E+\ln(8r)`$,

~~~math
        \boxed{\displaystyle
          H\gg_f \frac b{r^{f+2}}
                   \frac{(\ln Y_*)^{f+2}}{Y_*^{2f+1}} .}              \tag{6}
~~~

Use (4) with $\delta=1/(8r)$, $Y=Y_0+B_E+\ln(8br)$ and $v$ the indicator of one embedding of $E$. Here $Y_0$ is an absolute constant chosen sufficiently large. Thus $`\|T_{p,l}^E v\|_2^2`$ is the squared norm of the corresponding column of the matrix on embeddings of $E$.

Let $\gamma_p$ be the number of inertia orbits on the $b$ embeddings divided by $b$. By the [local different bound](../../research/lehmer-mahler-measure/local-frobenius-spectra-of-every-small-mahler-unit.md#a-restriction-on-the-galois-group-without-a-choice-of-prime) and the discriminant of a relative power basis,

~~~math
        \sum_p(1-\gamma_p)\ln p
            \le \frac{\ln|\Delta_E|}{b}
            \le \ln d+2H-\ln D_E
            \le \ln b+B_E+2H .
~~~

Indeed the orbit count is the sum of residue degrees and each local different exponent is at least the ramification index minus one. For the discriminant comparison the order $\mathcal O_E[\alpha]$ has absolute discriminant of magnitude $|\Delta_E|^m D_E^d$ by taking a basis of $\mathcal O_E$ times the relative power basis. It contains $\mathbb Z[\alpha]$, whose discriminant has magnitude at most $d^d e^{2(d-1)H}$ by Hadamard. Since $Q\gg Y^2/\ln Y$, at least half the primes in $\mathcal P$ have $\gamma_p\ge1/2$.

For one such prime choose $l\le f$ from (5) for the image of $\sigma_p$. The column in question is the law of the inverse random permutation applied to the specified embedding. Omitting the inertia factor, it is supported on at most $r$ points. Restoring inertia, the random output agrees with the one without inertia with probability $\gamma_p$. To see this, $g^{-1}$ first makes the embedding uniform, the fixed inverse Frobenius power preserves uniformity, and the mean probability of being fixed by an inertia element is the orbit count divided by $b$. Thus mass at least $1/2$ remains on those $r$ points. The squared column norm is at least $1/(4r)$ by Cauchy–Schwarz. Averaging over primes gives the asserted $\delta$ in (4). This proves (6) first with $Y$ in place of $`Y_*`$. Since $H\le1$, we obtain $b\ll_f r^{f+2}Y^{2f+1}$. Taking logs gives $`Y\ll_f Y_*+\ln Y`$, so $`Y\ll_f Y_*`$. Since $`Y\ge Y_*`$ this proves (6).

For $d\le2^J$ and bounded $r$, we may replace $`Y_*`$ on the right by $J$ at the expense of a constant depending on $f,r$, since $D_E\ge1$. For an abelian extension take $f=r=1$ and recover the [abelian subfield gain](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). If $G_E$ has an abelian subgroup of index $u$, take $f=r=u$. For every $g$ the orbit of the identity coset returns within $u$ steps, and the resulting power centralizes that subgroup. This includes all dihedral groups with $u=2$, giving

~~~math
                  H\gg b\,\frac{(\ln J)^4}{J^5}.
~~~

More generally, if every element has order at most $f$, one may take $r=1$. The bounds apply even if $E$ itself is not Galois and the prime window contains ramified primes. They leave open the case of records where no sufficiently large subfield or other sufficiently concentrated vector is available.
