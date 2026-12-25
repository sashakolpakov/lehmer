# A radial threshold for the fourth moment from Vandermonde determinants

## A bound for any selection of roots

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $0\lt H\le 1/4$. Put $L=\ln(1/H)$ and $`h_z=|\ln|z||`$ for a conjugate $z$. Choose any nonempty conjugation-invariant subset $J$ of the strictly contracting conjugates, and put

~~~math
       h=\sum_{z\in J}h_z,\qquad b=d\max_{z\in J} h_z .
~~~

Project in $`\ell^2(\mathbb N_0)`$ onto the real span of the real and imaginary parts of the sequences $`(z^j)_{j\ge0}`$ for $z\in J$. Write $`\Pi_J`$ for this projection. The normalized first column is $`v=\Pi_J e_0/(1-e^{-2h})`$.

**Theorem.** With an absolute implied constant,

~~~math
      \boxed{\displaystyle
         \rho_J=h\sum_{j\ge1}v_j^4
                 \ll \sqrt{\frac{bH L}{h}}.}                         \tag{1}
~~~

No restriction is needed on quotients of conjugates. The same statement applies to expanding conjugates by inversion. Compare the [earlier bound via products of conjugates](../2026-12-18/the-fourth-moment-from-products-of-conjugates.md), which has a stronger estimate in part of the range of very small $b$. For a positive fraction of the log mass, (1) reaches $b=o(1/L)$ for a vanishing fourth moment.

The arithmetic input is a product over **all** conjugates of one Vandermonde determinant on a set of exponents. The set need not be an arithmetic progression. We will take subsets of the large coefficients of the projection, allowing the exponents to have arbitrary gaps.

## Exponential sums on a set of exponents

Write $`z=e^{s_z+\mathrm i\theta_z}`$, so $`h_z=|s_z|`$. For a set $P$ of $k\ge1$ distinct integers of span at most $Q$ we claim

~~~math
    \boxed{\displaystyle
    \sum_{z\ {\rm conjugate}}
         \left|\sum_{p\in P} e^{\mathrm i p\theta_z}\right|^2
       \ll d k \ln(2k)+QH k^2.}                                      \tag{2}
~~~

Translate to $0\le p\le Q$. The element $`\prod_{p\lt p'}(\alpha^{p'}-\alpha^p)`$ is a nonzero algebraic integer by nontorsion. Its absolute norm is at least one. For $p\lt p'$ and $a=p'-p$,

~~~math
   |z^{p'}-z^p|
        \le e^{Q s_z^+}|1-e^{-a h_z+\mathrm i a\theta_z}|.
~~~

Put $r=e^{-1/k}$. For $`|w|\le1`$ use $`|1-rw|^2\ge r|1-w|^2`$ and expand $`\ln|1-rw|`$. Summing over ordered pairs of different indices gives

~~~math
  2\ln\left|\prod_{p\lt p'}(z^{p'}-z^p)\right|
        \le Q s_z^+ k^2 + O(k\ln(2k))
                      -\sum_{l\ge1}\frac{r^l}{l} A_l(z),
~~~

where

~~~math
       A_l(z)=\sum_{p,p'\in P}
            e^{-l h_z|p-p'|}e^{\mathrm i l(p-p')\theta_z}\ge0.
~~~

Indeed the diagonal correction is $k\ln(1/(1-r))$. The nonnegativity follows by integrating a squared modulus against the Poisson kernel of radius $`e^{-l h_z}`$, or a point mass when $`h_z=0`$. Also $`A_1(z)`$ differs from the squared modulus in (2) by at most $`Q h_z k^2`$. Keep the term $l=1$, use $r\ge e^{-1}$, and sum over the conjugates, using $`\sum s_z^+=H`$ and $`\sum h_z=2H`$. This proves (2).

## A local average of the exponential sum

Work on the circle in radians with normalized Haar measure. Write $\mathcal M$ for the uncentered maximal operator over arcs, and put

~~~math
           T(x)=\frac1k\sum_{p\in P}e^{\mathrm i p x},
           \qquad w=(\mathcal M |T|^2)^{1/2}.
~~~

We use two bounds with absolute constants. First $\mathcal M w\ll w$. To see this, for an arc $I$ containing $x$ split $`|T|^2`$ inside and outside the concentric triple arc, taking the whole circle when necessary. For the inner part, the weak $(1,1)$ maximal inequality integrated over $I$ after taking square roots bounds the average by $`O((|I|^{-1}\int_{3I}|T|^2)^{1/2})`$. For the outer part every testing arc meeting $I$ and the outer support can be enlarged to include $x$ at bounded cost in length. Both bounds are $O(w(x))$. The inequalities hold pointwise as the maximal function of a continuous function here is continuous by uniform continuity and translation.

For the second bound let $`\mathcal D_j`$ denote the dyadic subintervals at depth $j$ of the sorted list $P$, padded at the end with zeros in the sum up to a power of two less than $2k$. For $`D\in\mathcal D_j`$ let $`T_D`$ be the **unnormalized** sum on its actual entries. For every integer $u\ge1$,

~~~math
       w(x)^2\ll 2^{-u}
         + \frac{u+1}{k^2}
              \sum_{j=0}^{u}\sum_{D\in\mathcal D_j}|T_D(x)|^2 .       \tag{3}
~~~

Depths beyond the singleton level are omitted. Here is a proof uniform over arbitrarily large gaps in $P$. Every arc average at $x$ of $`|T|^2`$ is bounded up to an absolute factor by its average at $x$ against a centered wrapped Gaussian of standard deviation equal to the arc length in radians. The latter is

~~~math
       k^{-2}\sum_{p,p'\in P}e^{\mathrm i(p-p')x}K(p-p'),
          \qquad K(y)=e^{-c y^2}\quad(c>0).
~~~

Use the identity

~~~math
             K(y)=\int_0^\infty (1-|y|/l)_+\,lK''(l)\,dl .
~~~

It follows by integration by parts, and $`\int_0^\infty l|K''(l)|\,dl`$ is an absolute constant by scaling. The triangular factor is the probability that $p,p'$ fall in the same interval of a uniformly shifted partition of the real line into intervals of length $l$. Hence the average is bounded by a constant times $k^{-2}$ times the supremum, over partitions of the sorted list into consecutive pieces, of the sum of the squared moduli on the pieces.

Decompose each piece into maximal dyadic intervals through depth $u$, leaving at most two end fragments of total size at most $4k2^{-u}$, or no fragments when the singleton level is reached. Over all pieces the fragments contain at most $k$ actual entries, so the sum of squared errors is at most $4k^2 2^{-u}$. Each piece uses at most two dyadic intervals per depth. Apply Cauchy–Schwarz within each piece, then use disjointness across pieces. This proves (3).

## A single radial band

First suppose $`b/(2d)\lt h_z\le b/d`$ on $J$. Write $B$ for the Blaschke product of $J$, normalized by $B(0)=e^{-h}=\gamma$, and $`F(x)=|1-B(e^{\mathrm i x})|^2`$. The [projection formula](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#from-the-projection-to-additive-energy) gives

~~~math
    \int F=2(1-\gamma),\qquad
    \widehat F(j)=\frac{1-\gamma^2}{\gamma}v_j\quad(j\ge1),\qquad
    |v_j|\le1 .
~~~

We use the [weighted transfer (8)](../2026-12-18/the-fourth-moment-from-products-of-conjugates.md#from-a-sum-of-poisson-kernels-to-a-blaschke-product) for the weight $w$ above. Its proof only uses the factors in the chosen set and $\mathcal M w\ll w$, so does not need the arithmetic hypotheses in the earlier note. With $`P_a`$ denoting the circle Poisson kernel of radius $e^{-a}$ it gives

~~~math
       \int F w \ll \sum_{z\in J}\sinh(h_z)(P_{h_z}*w)(\theta_z)
                          \ll\sum_{z\in J} h_z w(\theta_z).            \tag{4}
~~~

For the last step each Poisson average is at most $\mathcal M w$ by the decreasing radial profile of the kernel on the circle.

Take $0\lt a\le1$ and let $P$ be any set of $k$ positive indices with $`|v_p|\ge a`$ and a common sign. The Fourier formula and $`|T|\le w`$ give

~~~math
      a h\ll \left|\int F T\right|\le\int F w .
~~~

By (4) and Cauchy–Schwarz, $`a^2\ll h^{-1}\sum_{z\in J}h_z w(\theta_z)^2`$. In (3) choose $`u=\lceil C_0\ln(2/a)\rceil`$ with $`C_0`$ an absolute constant sufficiently large to absorb the $2^{-u}$ term. On the other terms use $`h_z\le b/d`$ and (2). At any depth, the actual lengths of the dyadic pieces sum to $k$ and the sum of their squares is at most $2k^2 2^{-j}$. We obtain

~~~math
      a^2\ll\frac b h
        \left(\frac{(u+1)^2\ln(2k)}k
                         +\frac{(u+1) Q H}{d}\right).                \tag{5}
~~~

We next choose the span $Q$. Write $`N=N(a)=\#\{j\ge1:|v_j|\ge a\}`$, assuming $N>0$. Two bounds are

~~~math
         N\ll\frac1{h a^2},\qquad
         \sum_{j\ge1} j|v_j|^2\ll\frac{|J|}{h^2}
                         \ll\frac{d}{bh}.                            \tag{6}
~~~

The first follows from $`\sum_{j\ge0}v_j^2=1/(1-e^{-2h})`$. For the second, if $`B(X)=\sum c_j X^j`$, then $`\sum j|c_j|^2=|J|`$ by integrating $\overline{B(X)} X B'(X)$ on the unit circle and using the argument principle. The coefficients for $j\ge1$ satisfy $`v_j=-\gamma c_j/(1-\gamma^2)`$. The lower cutoff on $`h_z`$ gives $`|J|\le2dh/b`$.

By (6) at least $N/2$ of the indices are in $[0,X]$ where $`X=C_1 d/(bhNa^2)`$ with $`C_1`$ sufficiently large. At least $N/4$ have one common sign in that interval. Subdivide into intervals of length

~~~math
                 Q=\frac{c_1 d h a^2}{bH(u+1)}
~~~

with $`c_1`$ a sufficiently small absolute constant so that the last term of (5) is absorbed. One interval contains at least a constant times

~~~math
      N\min(1,Q/X)\gg \frac{N^2 h^2 a^4}{H(u+1)}
~~~

indices of the common sign. This uses $Nh^2 a^4/H=O(1)$ from (6). Take a subset of these indices of cardinality $k$ at least a fixed small multiple of the last expression and at most one plus that multiple, by rounding up. Thus $1\le k\ll 1/H$, again by (6), even for a band of arbitrarily small log mass. A real length $Q\lt 1$ is allowed and then an occupied interval has just one index.

Using this set in (5), with $\ln(2k)\ll L$, proves

~~~math
               (h N a^3)^2\ll \frac{bH L}{h}\ln^3(2/a).
~~~

For the dyadic levels $a=2^{-j}$, $j\ge0$, use $h N a^4\ll a\ln^{3/2}(2/a)\sqrt{bH L/h}$ and sum. This proves (1) on the band.

## Combining all bands

Partition $J$ by $`b_j/(2d)\lt h_z\le b_j/d`$ for $`b_j=2^{-j}b`$, $j\ge0$. Write $`h_j`$, $`F_j`$ and $`\rho_j`$ for the mass, squared distance function and normalized fourth moment on each nonempty band. Use $`\|\widehat G\|_4`$ for the sequence norm of Fourier coefficients. From the Fourier formula on a band,

~~~math
         \|\widehat F_j\|_4\ll h_j+h_j^{3/4}\rho_j^{1/4}
                          \ll h_j^{5/8}(b_j H L)^{1/8}.
~~~

The last inequality uses the band estimate and $`h_j^3\le b_j H L`$ since $`h_j\le\min(b_j,H)`$. The product of the normalized Blaschke factors gives $`F^{1/2}\le\sum_j F_j^{1/2}`$ pointwise. Cauchy–Schwarz with weights $2^{-j/16}$ gives $`F\ll\sum_j 2^{j/16}F_j`$. For nonnegative functions Fourier $\ell^4$ norm is monotone under pointwise domination, since $`\|\widehat G\|_4^2=\|G*G\|_2`$ by Parseval. Hence

~~~math
           h^{3/4}\rho_J^{1/4}\ll\|\widehat F\|_4
                     \ll \sum_j2^{j/16} h_j^{5/8}(b_j H L)^{1/8}
                     \ll h^{5/8}(b H L)^{1/8}.
~~~

Taking fourth powers yields (1).

## The Gaussian range and the remaining roots

Fix $0\lt \delta,\eta\lt 1$. Suppose the contracting conjugates satisfying

~~~math
          h_z\le \frac{c_{\delta,\eta}}{d L^3(\ln L)^4}               \tag{7}
~~~

carry log mass at least $\eta H$, with $`c_{\delta,\eta}>0`$ sufficiently small. Then for all sufficiently small $H$, uniformly on finite masks and $0\le t\le(1-\delta)H$, the [two pressure errors in (2)](signed-poisson-sums-on-parts-of-an-endpoint-functional.md#a-weaker-fourth-moment-hypothesis) are

~~~math
                    O_{\delta,\eta}\left(\frac{|I|H^2}
                                               {L(\ln L)^2}\right).
~~~

Indeed choose these roots for $J$. The functional defined by $v$ has $`H\sum_{j\ge1} v_j^2=H/(e^{2h}-1)\le1/(2\eta)`$. Its fourth moment in the normalization used there is $`H\rho_J/h\ll\eta^{-3/2}\sqrt{bL}`$ by (1), so the prescribed threshold follows from (7). More precisely if $`C_*`$ is the absolute constant in (1) and $`c_*`$ is the constant in the signed Poisson test for $\delta,C=1/(2\eta)$, one may take $`c_{\delta,\eta}=\eta^3(c_*/C_*)^2`$. The assumption can instead be imposed on the expanding side by reversal. Along sequences satisfying (7) for each fixed $\delta$ this also gives the [balanced return transition (9)](signed-poisson-sums-on-parts-of-an-endpoint-functional.md#consequence-for-balanced-return-counts). For instance, a fixed positive fraction of either mass below $1/(d L^4)$ suffices for all fixed $\delta$.

In particular, if along a sequence the first or second pressure error divided by $`|I|H^2`$ stays bounded below by a positive constant at some fixed subcritical fraction, the mass on **each** side of the circle can be restricted, up to $o(H)$, to at most $d H L^4$ conjugates. This follows by applying the preceding test at every fixed $\eta$ and counting the roots with $`h_z>1/(d L^4)`$. More generally the cardinality bound can be replaced by $dH L^3(\ln L)^4\omega(L)$ for any prescribed $\omega(L)\to\infty$, by using the reciprocal of $d L^3(\ln L)^4\omega(L)$ as the radial cutoff. By the [one-root result](sharp-subcritical-pressure-with-one-root-of-positive-share.md#the-estimate), no single root can carry a positive fraction along such a sequence. These estimates leave the case of many roots carrying the mass inside that cardinality bound, and do not establish a uniform positive lower bound on $H$.
