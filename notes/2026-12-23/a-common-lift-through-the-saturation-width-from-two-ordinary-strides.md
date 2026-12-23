# A common lift through the saturation width from two ordinary strides

Let $p>2^{N-1}$ be prime and let $x$ have order at least $N$ in its multiplicative group. The prime may have arbitrarily many more than $N$ bits. Put

~~~math
   S_m(z)=\ln\left|\sum_{i=0}^{m-1}\{0,z^i\}\right|,\quad
   S=S_N(x),\quad s=S/N,\quad \ell=\ln(1/s),\quad
   T=2S-S_{2N}(x),\quad D_q=S-\tfrac1q S_N(x^q).
~~~

Assume $s$ is sufficiently small. All constants below are absolute. In particular $N$ is large since $S\ge\ln 2$. We have $`T\le3D_q`$ for every integer $q\ge2$, and $`T\le2D_2`$. Indeed $`S_N(x^q)\le S_{qN}(x)`$, and grouping the $q$ consecutive blocks into pairs shows $`\lfloor q/2\rfloor T\le qD_q`$.

## A degree bound and an exact range for all coefficients

**Theorem.** There is a monic integral polynomial $G$ with unit constant term, vanishing at $x$ modulo $p$. Call an irreducible factor $P$ of $G$ **marked** if $P(x)=0\bmod p$. Each marked factor is the minimal polynomial of a reciprocal nontorsion unit $\alpha$. Write $`H_A=\ln M(A)`$ for log Mahler measure and put

~~~math
              Y=S-NH_G,\qquad f=\deg G,\qquad d=\deg P .
~~~

Then simultaneously for every marked $P$,

~~~math
 \boxed{\displaystyle
       0\lt Y\ll T,\qquad f\ell\ll Y,\qquad d\ell\ll s^{1/3}Y.}            \tag{1}
~~~

For any nonzero integer polynomial $F$ of degree $r$ and coefficient Euclidean norm $L$, take $\kappa=1$, or take $\kappa=2$ if $F(x^{-1})=0\bmod p$. We have

~~~math
 \boxed{\displaystyle
   r\left(s-\frac{Y}{2N}\right)+2d\ln L<\kappa\ln p
       \quad\Longrightarrow\quad
   \big(F(x)=0\bmod p\ \Longleftrightarrow\ P\mid F\big).}             \tag{2}
~~~

In particular one can use the same $\alpha$ for **all** widths and all coefficient vectors in the range. A version using only the original counts is

~~~math
                   rs+C\frac{s^{1/3}T}{\ell}\ln L<\kappa\ln p .        \tag{3}
~~~

For example, up to $rs\le(1-\eta)\kappa\ln p$ with $`0<\eta<1`$, one may take $\ln L\le c\eta\ell\ln p/(s^{1/3}T)$. There is no additional term of size $d\ln N$ in the test on the two-norm.

At the width $\ln p/s$ the extrapolated count $\exp(rs)$ reaches $p$. The strict saving in (2) covers the following range, including a small extension past that point,

~~~math
 \boxed{\displaystyle
     rs\le\kappa\ln p\left(1+\frac{Y}{4S}\right),\qquad
     \ln L\le c\frac{\ell\ln p}{N s^{4/3}}.}                           \tag{4}
~~~

Indeed $`0<Y/S<1`$, and $(1+u/4)(1-u/2)\le1-u/4$ for $u=Y/S$. Use (1) in the coefficient term and take $c$ sufficiently small. A bound on the largest individual coefficient $b$ gives $L\le b\sqrt{r+1}$, or $L\le b\sqrt{w}$ for $w$ occupied positions. The length factor matters for dense words.

## Choosing the recurrence and bounding its degree

Let $`\Lambda_x`$ be the integer relation lattice at width $N$. Use the greatest-rank minimizer $M$ of

~~~math
           \ln\det M+(N-\mathrm{rank}\,M)\ln\sqrt2,\qquad M\subseteq\Lambda_x ,
~~~

where determinant means covolume in the real span. Let $`k=N-\mathrm{rank}\,M`$. The [original prime size comparison (4)–(5)](the-original-prime-size-and-the-same-minimizing-partitions.md#one-algebraic-reading-at-a-given-multiplier) gives $1\le k\ll S$ and a nontorsion algebraic unit $\beta$ reducing to $x$ for which the same $M$ is the greatest-rank minimizer. With $`S'=S_N(\beta)`$,

~~~math
        S\le S'\le96 S,\qquad S'-S\ll N\exp(-cN/k).
~~~

Take $G$ to be the primitive gcd of the rows of $M$ regarded as polynomials, with positive leading coefficient. For any monic polynomial $A$ let $`D_A(v)`$ be the log volume of its first $v$ coefficient shifts and let $`E_A(v)=D_A(v)-vH_A`$, starting at zero. The [two-block estimate (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $\beta$ gives unit endpoints for $G$, $G(\beta)=0$, $1\le f\le k$, $`H_G>0`$ and

~~~math
 \begin{aligned}
       k\ell+E_G(N)&\ll S'-NH_G\ll 2S'-S_{2N}(\beta)
                   \\ &\le T+2(S'-S).
 \end{aligned}                                                         \tag{5}
~~~

Here $\ln(N/S')\asymp\ell$, and reduction gives the last inequality. Since $N/k\gg1/s$, the error $N\exp(-cN/k)$ is $o(k)$ uniformly as $s\to0$. Thus $`Y\asymp S'-NH_G`$, $Y\ll T$, and $`k\ell+E_G(N)\ll Y`$. In particular $`0<H_G<s`$.

Every marked factor is noncyclotomic. A cyclotomic factor of order $a$ marked at $x$ would give $x^a=1$, so $a\ge N$. The rows of $M$ would annihilate the first $N$ distinct powers of an order-$`a`$ root of unity. This contradicts the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), since $\ln\det M\ll S$ by the binary bound used in the original prime size comparison. Every factor is a unit polynomial with $`H_P\le H_G<s`$, so the marked factors are reciprocal by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169). In particular $P(x^{-1})=0\bmod p$ as well.

For $v\ge1$ we have

~~~math
             E_G(v)\ll Y\left(1+\frac{\ln^+(v/N)}{\ell}\right).        \tag{6}
~~~

The excess is nondecreasing by Jensen's inequality on each monic orthogonalized shift. This suffices for $v\le N$. For larger $v$, the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) bounds $`E_G(v)`$ by a constant times $`(E_G(N)+f)\ln(v/f)/\ln(N/f)`$. Here $\ln(N/f)\gg\ell$.

Write $`S_G(v)`$ here for log support of the binary readings in the integer quotient by $G$. By the [recurrence zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width),

~~~math
 \begin{aligned}
 S_G(v)&\le v H_G+O(E_G(v)+f)
           \le v H_G+O\left(Y\left(1+\frac{\ln^+(v/N)}{\ell}\right)\right),
 \\ S&\le S_N(\alpha)\le S_G(N)\le NH_G+O(Y)
 \end{aligned}                                                         \tag{7}
~~~

for $v\ge1$ and every marked root $\alpha$. At $`v<f`$ use the trivial $v\ln2$ bound in the first line. The second line uses reduction through the marked factor.

Take $m=\lceil Y/s\rceil\le N$. We have $m\gg f$, $ms\asymp Y$ and $`S_G(m)\ll Y`$. Consequently the negative log peak of a fair reading of width $m$ at any nontorsion root $\alpha$ of $G$ is $\ll ms$. By the [degree-uniform fourth-root bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates), its degree is

~~~math
                  d\ll m s^{4/3}/\ell\ll Y s^{1/3}/\ell .
~~~

This proves (1). The degree estimate used here allows arbitrary substitutions. Explicitly, if $`P(U)=P_0(U^a)`$ with $a$ maximal, then $`P_0`$ is irreducible and $\alpha$ has degree $a$ over $\mathbb Q(\alpha^a)$. The $a$ classes of positions add directly over that field. Shortening every class to $\lfloor m/a\rfloor$ gives a log support at $\alpha^a$ at most $`S_m(\alpha)/a`$. Since $a\le d\le f\ll m s/\ell$, this still gives rate $O(s)$ there. Applying the degree bound to $`P_0`$ and multiplying by $a$ gives exactly the stated estimate.

## A resultant estimate using a multiple

Let $P$ be any monic divisor of $G$ of positive degree $d$. The following estimate holds whenever $F$ is coprime to $P$, for arbitrary monic $G$,

~~~math
 \boxed{\displaystyle
       \ln|\mathop{\mathrm{Res}}(P,F)|
          \le rH_P+E_G(r)+d\ln L+\tfrac d2\ln(f/d).}                 \tag{8}
~~~

To see this write $G=PQ$. Take the first $r$ columns of shifts of $G$ together with the first $d$ columns of shifts of $FQ$, all fitting in width $r+f$. Factoring multiplication by $Q$ out of this matrix leaves a square Sylvester matrix of size $r+d$. Hence the joint log volume is

~~~math
               D_Q(r+d)+\ln|\mathop{\mathrm{Res}}(P,F)|.
~~~

On the other hand the first $r$ columns have log volume $`D_G(r)`$. The last $d$ arise by applying multiplication by $F$ to the first $d$ shifts of $Q$ in width $f$. The map from that ambient $f$-space has squared Frobenius norm $fL^2$, since its columns are shifts of $F$. On any $d$-dimensional subspace the sum of squares of the singular values is at most this amount. Thus the volume expansion on the span of the $d$ shifts of $Q$ is at most $(fL^2/d)^{d/2}$. The joint volume is at most the product of the two volumes. Using $`D_Q(r+d)-D_Q(d)\ge rH_Q`$ and $`H_G-H_Q=H_P`$ proves (8), also for $Q=1$.

Apply (8) to a marked $P$ and suppose $F(x)=0\bmod p$ but $P\nmid F$. The Sylvester matrix modulo $p$ has corank at least $\kappa$ since evaluation of its output at the common root $x$, and also at $x^{-1}$ when $\kappa=2$, gives zero. These functionals are independent in the second case since $x^2\ne1$ and $r+d\ge2$. Thus $p^\kappa$ divides its nonzero integer determinant, by Smith normal form. Since $d\ln(f/d)\le f$ and $`H_P\le H_G=s-Y/N`$, (6) and (8) imply

~~~math
     \kappa\ln p
       \le rH_P+d\ln L+
             C_0Y\left(1+\frac{\ln^+(r/N)}{\ell}\right).             \tag{9}
~~~

In fact one can replace the hypothesis in (2) by the stronger range

~~~math
      r\left(H_P+\epsilon\frac YN\right)+(1+\epsilon)d\ln L<\kappa\ln p,
      \qquad
      B=\frac{\ln p}{S},\qquad
      \epsilon=\frac{C_1}B\left(1+\frac{\ln B}{\ell}\right).          \tag{9a}
~~~

Here $`C_1`$ is a sufficiently large absolute constant. Since $B\gg1/s$, we have $\epsilon=O(s)$ uniformly. Hence (2) follows from (9a) by $`H_P\le s-Y/N`$.

To prove (9a), take $\ln^+0=0$ and put $t=r/N$. For $t\ge\kappa B/2$ the last term of (9) is at most $\epsilon tY$, since $(1+\ln t/\ell)/t$ decreases there. For $`t<\kappa B/2`$ that term is at most $(\epsilon/4)\ln p$ by $Y\le S$ and the choice of $`C_1`$. In this case $`rH_P<(\kappa/2)\ln p`$, so (9) forces $d\ln L\ge(\kappa/4)\ln p$ for small $s$. Again the entire error is covered by the extra terms on the left of (9a). This contradicts the strict inequality in both cases. The converse implication in (2) is immediate by reduction.

The same proof gives an exact multiplicity test. Fix $j\ge1$ and in (2) replace $L$ by

~~~math
             L\max_{0\le i\le\min(j-1,r)}\binom ri .
~~~

For $\kappa=1$ we then have $(U-x)^j\mid F\bmod p$ if and only if $P^j\mid F$ in $\mathbb Z[U]$. Here $U$ denotes the indeterminate. Indeed the first $j$ Hasse derivatives of orders $0,\ldots,j-1$ have at most this norm, and vanishing of all of them at $\alpha$ means multiplicity at least $j$ in characteristic zero. The same test with $\kappa=2$ works for simultaneous multiplicity at $x$ and $x^{-1}$.

## Consequences for order, short relations and substitutions

**Order.** Let $`a=\mathop{\mathrm{ord}}_p x`$ and $b=a/\gcd(a,2)$. Use $F(U)=U^b-1$ for odd $a$, and $U^b+1$ for even $a$. Then $F$ vanishes at both residues and at no marked root in characteristic zero. Since $L=\sqrt2$ fits (4), we get

~~~math
 \boxed{\displaystyle
      bs>2\ln p\left(1+\frac{Y}{4S}\right)
          \ge 2\ln p+c\frac{d\ell\ln p}{N s^{4/3}}.}                 \tag{10}
~~~

In particular the even-order case requires $as>4\ln p$. This restriction uses no assumption that $T/S$ tends to zero.

More generally, let $u$ be any divisor of $a$, let $\omega(u)$ count its distinct prime divisors and let $\varphi$ denote Euler's totient. Then

~~~math
 \boxed{\begin{aligned}
    \min\{\varphi(u)\ln2,\ 2^{\omega(u)}\ln(1+u)\}
                       &\le c\frac{\ell\ln p}{N s^{4/3}}
    \\[-2pt]
     &\Longrightarrow\quad
       as\,\frac{\varphi(u)}u>2\ln p\left(1+\frac{Y}{4S}\right).
 \end{aligned}}                                                       \tag{10a}
~~~

Apply (4) to $`F(U)=\Phi_u(U^{a/u})`$. Both residues give primitive $`u`$th roots after the indicated powering, and all complex zeros of $F$ are roots of unity. Its coefficient one-norm is at most $2^{\varphi(u)}$ by the product of linear factors. It is also at most $(1+u)^{2^{\omega(u)}}$. Indeed for $u>1$ write $`\Phi_u`$ as the product of $(1-U^v)^{\mu(u/v)}$ over $v\mid u$, where $\mu$ is the Möbius function. Truncate each power series through degree $\varphi(u)$ before multiplying. The $2^{\omega(u)}$ nonconstant factors each have one-norm at most $1+u$, and the coefficients needed are unchanged. Both bounds hold at $u=1$ as well.

For every fixed $`0<\delta<1`$, uniformly as $p$ grows, there is also the consequence

~~~math
    T\le(\ln p)^{1-\delta}\quad\Longrightarrow\quad
                 \varphi(a)s\ge 2\ln p-O_\delta((\ln p)^{1-\delta/2}).
                                                                         \tag{10b}
~~~

If $a>(\ln p)^6$ use $\varphi(a)\ge\sqrt{a/2}$, by the prime-power formula, and $s\ge(\ln2)/N\gg1/\ln p$. Otherwise $`2^{\omega(a)}\ln(1+a)\ll_\delta(\ln p)^{\delta/2}`$, since $(\omega(a)+1)!\le a$ by ordering its distinct prime divisors. Apply (3) with $`F=\Phi_a`$, which cannot vanish at $\alpha$. This proves (10b). For example, it applies to every input with $T\le(\ln N)^2$ for large $N$.

**Short relations.** In every consecutive interval of $m=\lceil Y/s\rceil$ positions there is a nonzero signed relation of weight $O(Y/\ell)$ whose polynomial vanishes modulo $G$. Indeed set $`k_0=\lceil A Y/\ell\rceil`$ with $A$ a sufficiently large absolute constant. Since $Y\gg\ell$, we have $`k_0\ll_A Y/\ell`$, and $`\ln(m/k_0)\ge\ell/2`$ for small $s$. Hence

~~~math
           \ln\binom m{k_0}\ge k_0\ln(m/k_0)>S_G(m)
~~~

by (7). Subtract two different subsets with equal remainders and translate. For example, if $g$ is the smallest support size of any nonzero signed relation in the original $N$ positions, this gives $`D_q\gg g\ell`$ simultaneously for all $q\ge2$. Likewise the least width of such a relation is $O(T/s)$.

**Substitutions at the tested stride.** Fix a marked $P$, write $`e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$, and let $2\le q\le N$. The [batch argument for interleaved supports](../2026-12-18/a-brunn-minkowski-deficit-for-interleaved-binary-powers.md#the-interleaved-supports) gives

~~~math
             S_N(x^q)\le \left\lceil\frac q{e_q}\right\rceil
                     S_N(\alpha)
                 \le \left\lceil\frac q{e_q}\right\rceil(S+O(Y)).     \tag{11}
~~~

Indeed split a length-$`N`$ word at $x^q$ into blocks with the lengths of the $q$ residue classes of a length-$`N`$ word at $x$. The log count is at most the sum of the individual log counts. Lift each class to $\alpha$, and group consecutive classes in batches of at most $`e_q`$. In each batch, the corresponding consecutive powers are linearly independent over $\mathbb Q(\alpha^q)$, so the class readings add directly and the product of their sizes is at most $`\exp S_N(\alpha)`$.

If $`e_q\ge2`$ then $`\lceil q/e_q\rceil/q\le2/3`$. Together with $`Y\ll T\le3D_q`$ this gives $`D_q\gg S`$. Thus $`D_q=o(S)`$ forces $`e_q=1`$ eventually for every marked polynomial. In particular a full substitution $`P(U)=P_0(U^a)`$ with $\gcd(a,q)>1$ is excluded. For $h=\gcd(a,q)$ this form gives degree $h$ over $\mathbb Q(\alpha^h)$ and hence $`e_q\ge h`$. At stride two this excludes every polynomial in $U^2$.

These bounds leave open a positive uniform lower bound for the ordinary rate. In the regime $`D_2=o(S)`$ the lifted degree must be $o(N s^{4/3}/\ell)$ and the two parity classes cannot be independent over the field generated by the square. Controlling smaller degrees in this regime remains necessary.
