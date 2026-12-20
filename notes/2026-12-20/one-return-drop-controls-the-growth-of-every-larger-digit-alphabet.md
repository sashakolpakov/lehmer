# One return drop controls the growth of every larger digit alphabet

## A bound in a finite group

Let $g_1,\ldots,g_m$ be any list in a finite abelian group. Write $M_j$ for the probability of returning to zero in $j$ independent steps $g_I-g_J$, where $I,J$ are independent uniform indices. Put

~~~math
 A=\left\{\sum_i a_i g_i:a_i\in\{0,1\}\right\},
 \quad bA=\left\{\sum_i a_i g_i:0\le a_i\le b,\ a_i\in\mathbb Z\right\},
 \quad W=-\ln M_m,\quad
 D=1-M_{m+1}/M_m .
~~~

**Theorem.** For $m\ge2$, $\max(D,1/m)\le u\le1/2$ and any integer $b\ge1$,

~~~math
      \boxed{\displaystyle
          \ln |bA|\ \le\ W+Cmu\ln((b+1)/u).}                         \tag{1}
~~~

Here and below constants are absolute. For $W\le m/8$ we have the complementary estimate

~~~math
                    \ln |5A|\ge W-O(e^{-m/4}).                       \tag{2}
~~~

Thus when $W\le m/8$ a sufficiently large increase between **any** two digit alphabets starting at $5A$ forces a drop in the next ordinary return probability. No hypothesis on the additive order of an entry is needed.

## Excluding inputs in the large width range

In the [two-count test (9)](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed) use $g_i=x^{i-1}$ modulo an $n$-bit prime with $x$ of order at least $n$, $m=\lfloor n/2\rfloor$ and

~~~math
               K=\left\lceil\frac{4m\ln2}{W}\right\rceil .
~~~

The goal is $D\ge2^{-K}$ for all sufficiently large $K$. If this fails, then $m\ge2^K$ by the [known range (10)](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed). Hence for all sufficiently large $K$ the bounds (1) and (2) give **simultaneously at every integer $b\ge5$**

~~~math
    \boxed{\displaystyle
       W-O(e^{-m/4})\ \le\ \ln |bA|
           \ \le W+C m 2^{-K}(K+\ln b).}                               \tag{3}
~~~

This excludes the following regimes regardless of how far $m$ exceeds $2^K$.

* If $|10A|/|5A|\ge\exp(m K^2 2^{-K})$, then $D\ge2^{-K}$ for large $K$.
* If $\ln |bA|\ge (1+\epsilon)W$ for a fixed $\epsilon>0$ at **any** $b\ge5$ with $\ln b=o(2^K/K)$ along a sequence with $K\to\infty$, the same conclusion holds eventually.

For example every sequence of violations must have $\ln |bA|=(1+o(1))W$ uniformly from $b=5$ to $\lfloor\exp(2^K/K^2)\rfloor$. In particular the proposed drop follows if that last digit alphabet already represents the whole prime cycle. Proving a sufficient increase on all the remaining inputs is open.

## A fixed threshold for the dimension

Let $\Lambda$ be the kernel of the map $\mathbb Z^m\to\langle g_1,\ldots,g_m\rangle$ sending $e_i$ to $g_i$. Set $\sigma=1024$. Choose a sublattice $U\subseteq\Lambda$ minimizing

~~~math
               r\ln\sigma+\ln\det U,\qquad
               r=m-\mathop{\mathrm{rank}}U ,
~~~

where each determinant is Euclidean covolume in the real span. Such a minimum exists by discreteness of integral exterior products. Write $\Pi$ for projection off the span of $U$ and put $J=\Pi\Lambda$. We will prove

~~~math
           \boxed{\displaystyle
             r\le 20m D+2,\qquad
             \ln\det U\le W+O(mu\ln(e/u)).}                          \tag{4}
~~~

The threshold in (4) is independent of $K$, the group and the list. This allows us to control both the dimension and the determinant of the same lattice.

Call a lattice stable here if every sublattice has determinant at least one. We use two elementary consequences of optimality.

1. $`U=\Lambda\cap\mathop{\mathrm{span}}U`$ and $J/\sigma$ is stable. Indeed completing $U$ inside its span could only decrease the covolume. Lift a basis of any sublattice of $J$ and adjoin it to $U$ to get the determinant inequality.
2. $\sigma U^\vee$ is stable, where the dual is taken in the span. A primitive rank-$`k`$ sublattice of $U^\vee$ is dual to a rank-$`k`$ orthogonal quotient of $U$. This follows by extending a basis to one of $U^\vee$ and using the dual basis in $U$. Testing the kernel in the minimum shows that the quotient has covolume at most $\sigma^k$.

The one lattice estimate used below is the [stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). For stable $L$,

~~~math
           \ln\sum_{v\in L}e^{-\|v\|^2/(2t^2)}
              \le -\mathop{\mathrm{rank}}(L)\ln(1-e^{-1/(4\pi e t^2)}).
                                                                         \tag{5}
~~~

### Transferring returns with a rank-dependent error

Use the lifted list in $\mathbb Z^m/U$, and denote its return probabilities by $M_j^U$. Let $X$ be the integer vector of net slot counts in the original walk at time $j$. Under the law conditioned on return, for $j\ge m+1$,

~~~math
                   \mathbb E\|\Pi X\|^2
                       \le\frac{2jr}m\frac{M_{j-1}}{M_j}
                       \le \frac{4jr}{m}.                             \tag{6}
~~~

For the proof set $V=m^{-1}\sum_i z_i$ with $z_i$ the phases of a uniform character on the original list, and $Y=|V|^2$. Replace $z_i$ by $z_i e^{\mathrm i t v_i}$ for a unit vector $v\in\mathbb R^m$. The integral of $Y(t)^j$ is the unnormalized characteristic function of $\langle v,X\rangle$ restricted to returns. Since

~~~math
              Y''(0)=\frac2{m^2}\left|\sum_i v_i z_i\right|^2
                        -\frac2m\sum_i v_i^2\Re(z_i\bar V)\ge -2/m,
~~~

its negative second derivative after taking the power is at most $2jY^{j-1}/m$. Sum over an orthonormal basis for the projection. Finally the ratios $M_j/M_{j-1}$ are nondecreasing by log convexity and are at least $1-D\ge1/2$ on this range.

Let $H_j$ be the conditional Shannon entropy in nats of $\Pi X$ given return. Comparison with the discrete Gaussian of scale $t$ on $J$, using (5) on $J/\sigma$, gives

~~~math
             H_j\le \frac{2jr}{mt^2}
                       -r\ln(1-e^{-\sigma^2/(4\pi e t^2)}).
~~~

At $j=2m$ take $t=10$ to get $H_{2m}\le r/20$. At arbitrary $j\ge m+1$ take $t=10\sqrt{j/m}$ to get $H_j\ll r\ln(ej/m)$.

On a return in the original group, fixing the projection fixes the lifted reading by primitivity in $\Lambda$. The most likely lifted reading is zero, since it is a difference of two independent identically distributed sums. Thus the largest conditional projection probability is at most $M_j^U/M_j$. In particular

~~~math
                  0\le\ln(M_j/M_j^U)\le H_j .                         \tag{7}
~~~

### The dimension from a Laplacian

We recall the [projected Laplacian calculation](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#the-derivative-on-the-lifted-torus) in the form needed here. Take Haar characters of $\mathbb Z^m/U$, including all components if there is torsion. Use the notation $z,V,Y$ above for these characters. Project by $P$ onto $`\mathop{\mathrm{range}}(\Pi)\cap\mathbf1^\perp`$, of rank $r'\ge r-1$. Every vector in this space generates translations of the character group. For the sum $\mathcal L$ of second directional derivatives along an orthonormal basis and the gradient in all phase coordinates,

~~~math
    \begin{aligned}
       \mathcal L Y
         &=\frac2{m^2}\|Pz\|^2-\frac2m\sum_i P_{ii}\Re(z_i\bar V)
            \le -\frac{2r'}m+\frac{2(1+m)}m(1-Y),
       \\ \|P\nabla Y\|^2&\le\frac4m(1-Y).
    \end{aligned}
~~~

Indeed $P$ annihilates constants, $P_{ii}\le1$, and both $\sum_i |z_i-V|^2$ and $\sum_i(1-\Re(z_i\bar V))$ equal $m(1-Y)$. For the gradient use $|\Im(z_i\bar V)|\le|z_i-V|$. Integrating $\mathcal L Y^{j+2}$ gives zero, hence

~~~math
        r'M_{j+1}^U\le(1+m+2(j+1))(M_j^U-M_{j+1}^U).
~~~

For $m\le j<2m$ and $r\ge1$, the log drop is at least $(r-1)/(6m)$ by $\ln(1+x)\ge x/(1+x)$ at $x=(r-1)/(1+m+2(j+1))$. Thus (7) gives

~~~math
        2mD\ \ge\ \ln(M_m/M_{2m})
              \ \ge\ \ln(M_m^U/M_{2m}^U)-H_{2m}
              \ \ge\ (r-1)/6-r/20.
~~~

This proves the first bound in (4), also immediate at $r=0$.

## The determinant from a later ordinary moment

Choose $j=\lceil C_0 m\ln(e/u)\rceil$ with a sufficiently large absolute $C_0$. Log convexity and (7) give

~~~math
             -\ln M_j^U\le W+2jD+O(r\ln(ej/m))
                        \le W+O(mu\ln(e/u)).                          \tag{8}
~~~

Here we use $r\ll mu$ from (4). The later time makes the Gaussian sum on the dual lattice small at a cost of only the error in (8).

Put $c=16j/m$. At a fixed lifted character, averaging over one extra common angle $\phi$ uniform in turns gives

~~~math
        |V|^{2j}\ll\sqrt j\,
               \mathbb E_\phi
                \exp\left(-2j\left(1-\Re(e^{2\pi\mathrm i\phi}V)\right)\right).
~~~

Indeed restrict to angles within $1/\sqrt j$ radians of alignment and use $|V|^{2j}\le e^{-2j(1-|V|)}$. Write $z_i=e^{2\pi\mathrm i y_i}$ and use $`1-\cos(2\pi t)\ge8\|t\|_{\mathbb R/\mathbb Z}^2`$. The integrand is bounded by the periodized Gaussian

~~~math
              \sum_{a\in\mathbb Z^m}e^{-c\|y+\phi\mathbf1+a\|^2}.
~~~

When integrated over lifted characters the Fourier series of this Gaussian retains precisely the frequencies in $U$. Its Fourier coefficients are nonnegative, so we may set $\phi=0$ for an upper bound. Poisson summation first on $\mathbb Z^m$ and then on $U$ in its span gives

~~~math
     M_j^U\ll
       \sqrt j\,(\pi/c)^{m/2}\sum_{v\in U} e^{-\pi^2\|v\|^2/c}
          =\frac{\sqrt j\,(\pi/c)^{r/2}}{\det U}
                     \sum_{w\in U^\vee} e^{-c\|w\|^2}.
~~~

By (5) on $\sigma U^\vee$ the last sum has logarithm at most $-m\ln(1-e^{-c/(2\pi e\sigma^2)})=O(mu)$ with our choice of $C_0$. Since $\pi/c<1$ and $\ln j\ll mu\ln(e/u)$ for $u\ge1/m$, combining with (8) proves the determinant bound in (4).

## Counting the enlarged alphabet

For clarity we give the [projected cube argument](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) with the volume estimated by Cauchy–Schwarz. Put $`U_0=\mathbb Z^m\cap\mathop{\mathrm{span}}U`$ and $Q=\Pi\mathbb Z^m$. The covolume of $Q$ is $1/\det U_0$ by extending an integral basis of $U_0$ to a unimodular basis. Put $Z=\Pi[0,1]^m$. We have

~~~math
             \mathop{\mathrm{vol}}_r Z
                  \le\binom mr^{1/2}
~~~

since this volume is the sum of absolute maximal minors of a matrix with orthonormal rows representing the projection, and their squared sum is one. Use the convention of volume one at rank zero.

For a sublattice $Q_0$ generated by any $r$ independent projected coordinate vectors, a fundamental parallelepiped lies in $Z$. In each coset of $Q_0$ the translates of that parallelepiped by points in $Q\cap bZ$ in the coset have disjoint interiors and lie in $(b+1)Z$. Multiply the resulting bound by $[Q:Q_0]$. Each projection allows at most $[U_0:U]$ different group readings. Therefore

~~~math
       |bA|\le [U_0:U]\det U_0\,(b+1)^r\binom mr^{1/2}
               =\det U\,(b+1)^r\binom mr^{1/2}.
~~~

Use (4) and $\ln\binom mr\ll mu\ln(e/u)$ to obtain (1).

Finally take five independent fair binary words and sum their readings. The collision probability of this law supported in $5A$ is

~~~math
       \mathbb E\prod_i\left(\frac{1+\Re z_i}{2}\right)^5
          \le \mathbb E \exp\left(-\tfrac52m(1-|V|)\right)
          \le M_m+e^{-m/2},
~~~

using the original finite group. The first inequality is arithmetic-geometric means followed by $1-t\le e^{-t}$. For $|V|\ge4/5$ use $-\ln |V|\le(5/4)(1-|V|)$, and on the rest the integrand is at most $e^{-m/2}$. Cauchy–Schwarz gives (2). This finishes the proof.

## A range of multiplicative orders at arbitrarily large widths

There is a consequence involving just the order and its prime factors in the original prime group. Continue with the two-count test above. Let $R$ be the multiplicative order of $x$. Let $P_K$ be the first $K$ distinct prime divisors of $R$ in increasing order, taking all if there are fewer. Put

~~~math
                      R_K=R\prod_{\ell\in P_K}(1-1/\ell).
~~~

Along every sequence of violations with $K\to\infty$,

~~~math
                    \boxed{\displaystyle R_K\ge(1-o(1))mK/2.}          \tag{9}
~~~

Hence for every fixed $\delta>0$ the proposed drop $D\ge2^{-K}$ holds throughout $R_K\le(1-\delta)mK/2$ for all sufficiently large $K$, regardless of $m$. This uses Euler's totient $\varphi(R)$ itself whenever $R$ has at most $K$ distinct prime factors. In particular it gives the drop up to $(1-\delta)mK$ at even orders. When $R$ is divisible by every prime up to $K$, it gives the drop up to $(1-\delta)(mK/2)\ln K$, since the reciprocal product dominates the harmonic sum through $K$ by geometric expansion.

### Compressing the full multiplicative orbit

Write $Y_R$ for the number of binary sums over the whole orbit $1,x,\ldots,x^{R-1}$. The [multiplicative coset estimate before (6)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) gives

~~~math
                    \ln|A|\gg m\min(1,(\ln p)/R).
~~~

By (3) applied to $5A$, $\ln|A|=O(m/K)$. Thus $R/\ln p\to\infty$, and [the full cycle bound (6)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) gives $\ln Y_R\ge(1-o(1))\ln p$.

Keep the first $K-\lceil 5\log_2 K\rceil$ prime factors from $P_K$ if available, dropping also any exceeding $K^2$. Let $d$ be their product, with empty product one. Then

~~~math
             w=R\varphi(d)/d=(1+o(1))R_K .
~~~

Indeed the $O(\ln K)$ factors dropped at the end of the ordered list each have reciprocal $O(1/K)$, and the sum of reciprocals of the factors larger than $K^2$ is at most $1/K$. Also $\ln(2d)=O(K\ln K)$.

For $d>1$ put $a=R/d$. Group the exponents in a full binary sum by residue modulo $a$. Each group contributes $x^j f_j(x^a)$ with $0\le j<a$, where $f_j$ has degree less than $d$ and binary coefficients. Since $x^a$ has order $d$ and $p$ does not divide $d$, it is a zero of the cyclotomic polynomial $\Phi_d$ in the prime field. Replace each $f_j$ by its remainder modulo $\Phi_d$ over the integers. This represents every full binary sum on the first $w$ sites.

All coefficients after division have absolute value at most an integer $B\ge5$ satisfying

~~~math
                     \ln B\ll 2^{\omega(d)}\ln(2d)
                                  =o(2^K/K),                          \tag{10}
~~~

where $\omega(d)$ counts distinct prime factors. To check this, the product
$\Phi_d(Z)=\prod_{v\mid d}(1-Z^v)^{\mu(d/v)}$ uses the Möbius function $\mu$. Both $\Phi_d$ and its reciprocal series truncated through degree $d$ have coefficient one-norm at most $(d+1)^{2^{\omega(d)}}$, by multiplying truncated geometric series and binomials. The reversed quotient in monic division is the initial segment of the reversed dividend times the reciprocal of the reversed divisor. The latter divisor is again $\Phi_d$ by reciprocity. Thus the quotient has one-norm at most $d(d+1)^{2^{\omega(d)}}$. Subtracting its product with $\Phi_d$ gives the asserted bound for the remainder, using $2^{\omega(d)}\le 2^K/K^5$. When $d=1$ simply use the original word and $B=5$.

Partition these $w$ positions into intervals of length at most $m$. On each interval the possible readings with coefficients in $[-B,B]$ have cardinality at most $|2B A|$, by translation of the digit range and dilation of the powers. Consequently (3) and (10) give

~~~math
             (1-o(1))\ln p
                 \le\ln Y_R\le\lceil w/m\rceil \ln|2B A|
                 \le\lceil w/m\rceil(1+o(1))W.
~~~

Since $\ln p\sim2m\ln2$ and $W\sim4m\ln2/K$, this proves (9).
