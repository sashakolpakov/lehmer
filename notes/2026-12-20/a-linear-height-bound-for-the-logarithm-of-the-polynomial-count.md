# A linear height bound for the logarithm of the polynomial count

For $P(X)=c\prod_i(X-\alpha_i)$ put $H(P)=\ln M(P)=\ln|c|+\sum_i\ln^+|\alpha_i|$. We use the full log Mahler measure, without dividing by the degree. Let $D\ge2$ be an integer. Write $\mathcal P(D,H)$ for the nonzero integer polynomials of degree at most $D$ with $H(P)\le H$, and $\mathcal U(D,H)$ for the monic irreducible polynomials of nontorsion units among them.

**Theorem.** For $0\le H\le1$, with absolute implied constants,

~~~math
 \boxed{\begin{aligned}
    \ln\left(1+\sum_{P\in\mathcal U(D,H)}\deg P\right)
                  &\ll \frac{H D}{\ln(2D)},
    \\ \ln\#\mathcal P(D,H)
                  &\ll \frac{H D}{\ln(2D)}+\sqrt D .
 \end{aligned}}                                                       \tag{1}
~~~

The first estimate holds also upon restricting to polynomials whose positive exponents have gcd one. The second applies in particular to squarefree polynomials. For every fixed $H_{\max}\ge1$ both estimates hold on $0\le H\le H_{\max}$ with constants depending only on $H_{\max}$.

The [fixed-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $O_{H_{\max}}(D/\ln(2D))$ for the logarithm. Here the gain for small $H$ comes from covering the arcs on which a product of Blaschke factors is small. We specify a larger set of small **fixed** total length containing those arcs. This costs a constant per marked interval on the main scale, even when the fraction of marked intervals tends to zero. A bounded analytic function determined by the larger set can be approximated by a multiple of the actual product. This suffices to compare the integer polynomials.

## Squarefree polynomials at small measure

For an absolute $H_0\in(0,\ln2)$ chosen below and $0\le H\le H_0$, we first prove that the logarithm of one plus the number of monic squarefree polynomials of degree exactly $d$ and log measure at most $H$ is

~~~math
                  O\left(\frac{H d}{\ln(2d)}
                                +d^{5/8}\sqrt{\ln(2d)}\right).        \tag{2}
~~~

Take $d$ sufficiently large. Write $\mathbb D$ for the open unit disk, $\mathbb T$ for its boundary and $\mu$ for normalized angular measure on $\mathbb T$. Angular distances and radii are measured in radians.

### The reflected roots

Use the [reflected power sums](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md#fold-the-roots-outside-a-variable-circle). For $0\le L\le(\ln d)/16$ put $R=e^{L/d}$ and $v_i=\alpha_i/R$. Keep $w_i=v_i$ for $|v_i|\le1$ and use $w_i=1/\overline{v_i}$ otherwise. Set

~~~math
  A(z)=\prod_{|v_i|>1}\frac{1-v_i z}{1-w_i z},\quad
  B(z)=\sum_{k\ge1}\left(\sum_i w_i^k\right)z^k,\quad
  U(z)=\sum_{k\ge1}R^{-k}\left(\sum_i\alpha_i^k\right)z^k .
~~~

We have $A(0)=1$ and constant boundary modulus $\prod_{|v_i|>1}|v_i|\le e^H$. Formally at zero,

~~~math
               U=B-zA'/A,\qquad
               \|B\|_d^2\ll d\ln d,\qquad
               \|J\|_d^2=\sum_{k=1}^d\frac{|[z^k]J|^2}{k}.           \tag{3}
~~~

The identity follows by logarithmic differentiation. For the bound put $\rho=e^{-1/d}$. The logarithmic expansion gives

~~~math
   \sum_{k\ge1}\frac{\rho^k}{k}\left|\sum_i w_i^k\right|^2
                           =-\sum_{i,j}\ln |1-\rho w_i\overline{w_j}|.
~~~

The diagonal costs at most $d\ln(1/(1-\rho))$. Off the diagonal,

~~~math
     |1-\rho w_i\overline{w_j}|
       \ge \sqrt\rho\,|1-w_i\overline{w_j}|
       \ge \frac{\sqrt\rho\,|\alpha_i-\alpha_j|}
                       {R\max(1,|v_i|)\max(1,|v_j|)} .
~~~

The last inequality is equality if exactly one root is reflected. Otherwise use $|1-w_i\overline{w_j}|\ge|w_i-w_j|$. The product of $|\alpha_i-\alpha_j|$ over ordered distinct pairs is the absolute discriminant and is at least one. Thus the off-diagonal sum is at most $d(d-1)(\ln R-\tfrac12\ln\rho)+2(d-1)H$. This proves (3) since $\rho^k\ge e^{-1}$ through $d$.

## A small family of sets of arcs

We construct a choice of $L$ and a union $E\subseteq\mathbb T$ of arcs with the following properties. For $I(\theta,s)$ the closed arc of radius $s$ about angle $\theta$,

~~~math
 \begin{aligned}
       \mu(E)&\le 1/4096,
       \\ |A(z)|\le1/2,\quad z\in\mathbb D
                  &\quad\Longrightarrow\quad
                       I(\arg z,1-|z|)\subseteq E,
       \\ \sup_{z\in\mathbb D}|A'(z)|&\ll d^3 .
 \end{aligned}                                                        \tag{4}
~~~

The logarithm of the number of possible pairs $(L,E)$ is $O(Hd/\ln d+(\ln d)^2)$. The value $A(0)=1$ excludes the origin from the second line.

### Radial groups

Put $T=\lfloor(\ln d)/32\rfloor$, $D_0=d/T$ and $s_i=T2^{-i}$ for $0\le i\le m=\lfloor\log_2 T\rfloor$. Take an integer $l$ uniformly from $T,\ldots,2T-1$. For each $l$ choose

~~~math
           L=l+j/(4d),\qquad 0\le j\le2d,\quad j\text{ integral},
~~~

so that $\big|L-d\ln|\alpha_i|\big|\ge1/(16d)$ for every nonzero root. Each root rules out at most one grid point. For every zero $\xi=1/v_i$ of $A$ we therefore have $1-|\xi|\gg d^{-2}$. Dividing each factor by $|v_i|$ gives a disk automorphism up to a constant phase. Its derivative on the disk is bounded by $2/(1-|\xi|)$. The product rule now gives the last line of (4).

For each reflected root use $\Delta=d\ln|\alpha_i|-L>0$. The far group consists of $\Delta>T$. Use group $i$ for $s_i/2\lt\Delta\le s_i$ when $0\le i\lt m$, and group $m$ for $0\lt\Delta\le s_m$. Denote their populations by $r_{\rm far},r_i$. The union of the possible reflected roots over all $l$ has size at most $HD_0$, since each has $\ln|\alpha_i|>T/d$. A fixed root can belong to group $i$ for at most $O(s_i)$ choices of $l$, even with the perturbation, since $s_i\ge1$. Consequently

~~~math
                 r_i\le HD_0,\qquad
                 \mathbb E_l r_i\ll 2^{-i}HD_0 .                       \tag{5}
~~~

For each group $g$ let $\nu_g$ be the measure placing mass $1-|\xi|$ at the angle of each corresponding zero $\xi$. Use cell scales $h_i=s_i/d$ and $h_{\rm far}=T/d$. Then

~~~math
            \nu_i(\mathbb T)\le r_i h_i,\qquad
            \nu_{\rm far}(\mathbb T)\le H .
~~~

Indeed $1-|\xi|=1-e^{-\Delta/d}\le\Delta/d$. In group $g$ use $J_g=\lceil2\pi/h_g\rceil$ equal angular cells, with endpoints included. Put $b_i=(i+1)^{-2}$ and $b_{\rm far}=1$.

### Which cells must be covered

For a sufficiently small absolute $c_0>0$, mark in each group $g$ all cells meeting any arc

~~~math
       I(\theta,s)\quad\text{with}\quad
        0\lt s\le\pi,\qquad \nu_g(I(\theta,s))\ge c_0 b_g s .        \tag{6}
~~~

If $z\ne0$ and $|A(z)|\le1/2$, write $t=1-|z|$ and $\theta=\arg z$. The product of the squared moduli of the normalized disk factors is at most $1/4$. Hence

~~~math
 \begin{aligned}
   3/4 &\le \sum_{\xi}\frac{(1-|z|^2)(1-|\xi|^2)}
                                      {|1-\overline\xi z|^2}
       \\ &\ll \sum_g \int\frac{t}{t^2+\mathop{\mathrm{dist}}(\theta,\phi)^2}
                                                \,d\nu_g(\phi)
       \\ &\ll \sum_g\sup_{t\le s\le\pi}\frac{\nu_g(I(\theta,s))}{s}.
 \end{aligned}
~~~

The first inequality uses $1-\prod x_i\le\sum(1-x_i)$ for numbers in $[0,1]$. The denominator in the next line is controlled by $|1-r e^{i\psi}|^2=(1-r)^2+2r(1-\cos\psi)$ with $r=|z\xi|$, treating $r\le1/2$ separately. The last bound follows by summing first over distance at most $t$ and then over dyadic annuli, costing a geometric series. As $\sum_g b_g\le3$, some group has an arc as in (6) with that center and $s\ge t$. Thus the union of the marked cells contains $I(\theta,t)$.

Write $k_g$ for the number of marked cells. We have

~~~math
       k_g\ll r_g+\frac{\nu_g(\mathbb T)}{b_g h_g},\qquad
       k_i\ll(i+1)^2r_i,\qquad k_{\rm far}\ll H D_0 .                 \tag{7}
~~~

In fact the arcs of radius below $h_g$ meet only cells within $O(h_g)$ of an atom, costing $O(r_g)$ cells. For the others choose one witnessing arc per cell they mark. From that finite family greedily choose disjoint arcs in decreasing order of radius, discarding each arc that meets a chosen one. Every cell in question is covered by a chosen arc dilated by a factor of four. The total radius of the disjoint arcs is at most $\nu_g(\mathbb T)/(c_0 b_g)$ by (6). Since cell lengths are comparable to $h_g$, this proves (7).

### Enlarging the marked sets

Fix $\delta_g=b_g/16384$. By (5) and (7),

~~~math
             k_i/J_i\ll H(i+1)^2 2^{-i},\qquad
             k_{\rm far}/J_{\rm far}\ll H .
~~~

Choose $H_0$ sufficiently small, once and for all, so $k_g\le\delta_g J_g/4$ for every group. This is possible since $(i+1)^4 2^{-i}$ is bounded. For large $d$, $\delta_g J_g\ge4$ for every group.

For $J$ cells and $k\le\delta J/4$ with $\delta J\ge4$ and $\delta\le1$, there is a family of sets of at most $\lfloor\delta J\rfloor$ cells covering every $k$-subset by containment, with logarithmic size

~~~math
                       O(k\ln(2/\delta)+\ln(2J)).
~~~

Indeed a uniformly chosen subset of size $\lfloor\delta J\rfloor$ contains a given $k$-set with probability at least $(\delta/2)^k$ by sampling without replacement. Take $\lceil(2/\delta)^k(J+1)\rceil$ independent choices and use the union bound over at most $2^J$ subsets. For $k=0$ one can just take the empty set.

Fix such a family for each set of parameters. In group $g$ select a member containing all its marked cells. Let $E$ be the union of the selected cells over the groups. Its normalized length is at most $\sum_g\delta_g\le1/4096$, and (4) holds. By (5) and (7), the expected logarithmic cost of specifying the selected members over the choice of $l$ is at most

~~~math
      O\left(H D_0\left(1+\sum_{i\ge0}2^{-i}(i+1)^2\ln(i+2)\right)
                              +(1+m)\ln d\right).
~~~

Choose an $l$ achieving at most this bound. Recording $L$ and all $k_g$ costs $O((1+m)\ln d)$ in the logarithm. For each such record retain only parameter choices for which the product of the family sizes satisfies the stated cost bound. This proves the claimed bound on the number of possible pairs $(L,E)$.

## A common analytic function for each record

Define

~~~math
       W(z)=\exp\left(128\left(\mu(E)-
                   \int_E\frac{\zeta+z}{\zeta-z}\,d\mu(\zeta)\right)\right),
                    \qquad z\in\mathbb D .
~~~

It is analytic, $W(0)=1$, and $`\|W\|_\infty\le e^{1/32}`$ on the open disk, since the real part of the kernel is nonnegative. Where $|A(z)|\le1/2$, the real part of the integral is at least $1/(2\pi)$. In fact, for $t=1-|z|$ the arc in (4) has normalized length $t/\pi$, and on it

~~~math
          \mathop{\mathrm{Re}}\frac{\zeta+z}{\zeta-z}
                   =\frac{1-|z|^2}{|\zeta-z|^2}\ge\frac1{2t}
~~~

by $|\zeta-z|^2\le t^2+|z|t^2$. Therefore $|W(z)|\le e^{-20}$ on this entire set.

Put $s=\lceil\ln d\rceil$ and $W_0=W^s$. Although $W_0$ depends only on the common record, for every associated $A$ there are bounded analytic functions $F,G$ on $\mathbb D$ with

~~~math
       F=AG,\qquad F(0)=1,\qquad
       \|F\|_\infty+\|G\|_\infty\ll d^{1/32},\qquad
       \|F-W_0\|_\infty\ll d^{-16}.                                  \tag{8}
~~~

To see this, fix a smooth cutoff $\chi$ on $[0,\infty)$ with values in $[0,1]$, zero through $1/16$ and one from $1/4$ onwards. Form the smooth function

~~~math
           h(z)=\chi(|A(z)|^2)W_0(z)/A(z)
~~~

with value zero near the zeros of $A$. Its supremum is at most $4e^{s/32}$. Its derivative $\bar\partial h$ is supported where $1/4\le|A|\le1/2$, a compact subset of the open disk since $A$ is continuous up to the boundary with boundary modulus at least one. Differentiation gives

~~~math
        \|\bar\partial h\|_\infty
                  \ll \|A'\|_\infty e^{-20s}\ll d^{-17}.
~~~

Here $\bar\partial=(\partial_x+i\partial_y)/2$. With $dS$ for ordinary plane area, the Cauchy transform

~~~math
                v(z)=\frac1\pi\int_{\mathbb D}
                          \frac{\bar\partial h(w)}{z-w}\,dS(w)
~~~

satisfies $\bar\partial v=\bar\partial h$ by the Cauchy–Pompeiu formula. Its supremum on the disk is at most $`4\|\bar\partial h\|_\infty`$ by integrating $1/|z-w|$ out to distance two. Thus $g=h-v$ is analytic and $`\|Ag-W_0\|_\infty\ll d^{-17}`$, since $Ah-W_0$ vanishes where $|A|\ge1/2$ and elsewhere has modulus at most $e^{-20s}$. In particular $g(0)=1+O(d^{-17})$. Taking $G=g/g(0)$ gives (8), including the error from normalization.

## Comparing the power sums

With $U,B$ as in (3), use the formal product $V=FU$. It is the series of an analytic function on $\mathbb D$ by

~~~math
                 V=FB-zGA' .
~~~

For a series $J$ with zero constant term and bounded analytic $T_1$ we have $`\|T_1 J\|_d\le\|T_1\|_\infty\|J\|_d`$. Indeed each unweighted sum of squared coefficients up to index $k$ satisfies the corresponding bound by truncating $J$ at $k$ and applying Parseval, first on circles of radius below one and then by a limit. Sum those inequalities with the nonnegative weights giving $1/k$ by summation by parts. Also $`\|zA'\|_d^2\le d\|A\|_\infty^2`$. Thus (3) and (8) give

~~~math
         \|V\|_d\ll d^{1/32}\sqrt{d\ln d},\qquad
         \|W_0 V\|_d\ll d^{1/16}\sqrt{d\ln d}.                        \tag{9}
~~~

Record the nearest integers $a_k$ to the real parts of the coefficients $[z^k]W_0 V$ divided by $k R^{-k}/8$ for $1\le k\le d$. It follows that

~~~math
   \sum_{k=1}^d k|a_k|
      \le\sum_{k=1}^d k a_k^2
      \ll e^{2L}\|W_0 V\|_d^2
      \ll d^{5/4}\ln d .
~~~

We used that rounding a real number to the nearest integer increases its absolute value by at most a factor of two. The number of signed integer sequences with $\sum k|a_k|\le J_0$ has logarithm $O(\sqrt{1+J_0})$. Indeed it is bounded above by $e^{t J_0}\prod_{k\ge1}(1-e^{-tk})^{-2}$, whose logarithm is at most $t J_0+2\sum_{j\ge1}1/(t j^2)$ by power series expansion. Take $t=(1+J_0)^{-1/2}$. The added logarithmic cost is therefore $O(d^{5/8}\sqrt{\ln d})$.

Suppose two polynomials have the same $(L,E)$ and rounded integers. Subscript their other functions by $1,2$. If the first difference of their power sums occurs at $k$, Newton's identities give $k\le d$ and an absolute difference at least $k$. Indeed the coefficients of higher degree then agree, and the power sum difference equals $-k$ times a nonzero integer coefficient difference. Since $F_i(0)=1$, the real number

~~~math
      [z^k]F_1F_2(U_1-U_2)
               =[z^k]\big(F_2 V_1-F_1 V_2\big)
~~~

has magnitude at least $kR^{-k}$. Replacing $F_2,F_1$ on the right by $W_0$ changes the coefficient by at most

~~~math
          O(d^{-16})\sqrt k\,(\|V_1\|_d+\|V_2\|_d)
                              =o(kR^{-k})
~~~

by coefficient Cauchy–Schwarz, Parseval, (8), (9) and $R^{-k}\ge d^{-1/16}$. The real part after this replacement has magnitude at most $kR^{-k}/8$ by the common rounding. This is impossible. Hence the records separate the polynomials. Summing the logarithmic costs proves (2), increasing the constant at bounded degrees by the coefficient bounds $|[X^j]P|\le e^H\binom dj$.

## Nontorsion factors and all multiplicities

For large $D$ the minimal polynomial $P$ of every nontorsion unit of degree at most $D$ satisfies

~~~math
                        H(P)\gg 1/\ln^3(2D) .                         \tag{10}
~~~

This follows from the [Dobrowolski lower bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) and positivity at bounded degrees. For $H\le H_0$ sum the count in (2) over degrees through $D$ and include the factor $D$ for weighting by degree. If the unit list is nonempty, (10) makes $D^{5/8}\sqrt{\ln(2D)}+\ln(2D)$ negligible compared with $HD/\ln(2D)$ as $D\to\infty$. For $H_0\le H\le H_{\max}$ the [fixed-measure estimate](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) with $M=e^{H_{\max}}$ suffices because $H_0$ is absolute. This proves the first part of (1), including bounded degrees by finiteness at bounded degree and measure.

It also proves the same estimate with $\mathcal U(D,H)$ enlarged to all irreducible integer polynomials in the list with positive log measure, positive leading coefficient and content one. Indeed for $H\lt\ln2$ all are monic with constant term of absolute value one. The only primitive irreducible polynomial with zero constant term and positive leading coefficient is $X$, of measure one. For higher $H$ the same fixed-measure estimate applies. The enlarged list therefore satisfies (10) and the first part of (1).

In a general factorization of degree at most $D$, the number of these factors of positive log measure with repetitions is $O_{H_{\max}}(\ln^3(2D))$ by (10) and additivity. Suppose $H>0$. For each factor $P_i$ round its log measure up to a member $H_i$ of $H,H/2,H/4,\ldots$ with $H_i\le2H(P_i)$. Specifying the number of factors and their ordered list of rounded heights costs $O_{H_{\max}}(\ln^4(2D))$ in the logarithm, since (10) leaves at most $O_{H_{\max}}(1+\ln\ln(2D))$ possible levels. For any retained list we have $\sum_i H_i\le2H$. Counting each factor at degree cutoff $D$ by the enlarged first estimate in (1) costs in total at most

~~~math
                 O_{H_{\max}}\left(\frac{D}{\ln(2D)}\sum_i H_i\right)
                           \ll_{H_{\max}}\frac{H D}{\ln(2D)}
~~~

in the logarithm. At $H=0$ there are no such factors.

By Kronecker's theorem the remaining primitive irreducibles are $X$ and the cyclotomic polynomials. Products of these, with repetitions, cost $O(\sqrt D)$ in the logarithm. For completeness the number of indices $j$ with $\varphi(j)\le x$ is $O(x)$ for $x\ge1$. Indeed

~~~math
        \sum_{j\le y}\left(\frac{j}{\varphi(j)}\right)^2
          \le y\prod_{\ell\ {\rm prime}}
              \left(1+\frac{(1-1/\ell)^{-2}-1}{\ell}\right)\ll y
~~~

by expanding the product over prime divisors. This bounds the number of eligible $j$ in $2^k x\lt j\le2^{k+1}x$ by $O(2^{-k}x)$ for $k\ge0$. Thus $\sum_{j\ge1} e^{-v\varphi(j)}\ll1/v$ for every $v>0$ by partial summation. The logarithm of the number of cyclotomic products of degree at most $D$ is bounded by

~~~math
       tD+\sum_{k\ge1}\frac1k\sum_{j\ge1}e^{-tk\varphi(j)}
                     \ll tD+1/t .
~~~

Use $t=D^{-1/2}$. There are at most $D+1$ choices for the power of $X$ and at most $2e^{H_{\max}}$ choices for the signed integer content. This proves (1). The estimate leaves open whether the nontorsion unit list is empty for some absolute $H>0$ at every degree cutoff.
