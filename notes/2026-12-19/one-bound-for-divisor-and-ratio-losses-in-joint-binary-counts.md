# One bound for divisor and ratio losses in joint binary counts

A joint reading can lose support in two ways. An individual progression can miss some of the original support, and different progressions can give dependent readings of the same bits. We prove that these losses have a **single** bound. For any fixed list of distinct primes at least five, their combined cost is at most one ordinary two-block loss at half width, to leading order. The bound does not grow with the number of primes.

## Finite data and the result

At width $n=2^j$ use a pair $(p,x)$ minimizing the number $Y_n(x)$ of sums of subsets of $1,x,\ldots,x^{n-1}$ over primes of bit length $n^2$ and multipliers of order at least $n^2$. Use the notation

~~~math
         S=\ln Y_n(x),\qquad s=S/n,\qquad
         b=1-\frac{\ln Y_{2n}(x)}{2S},\qquad
         Q=2\ln Y_{n/2}(x)-S.
~~~

All results here are as $s,b\to0$, uniformly at ties. For any fixed finite nonempty set $I$ of distinct positive exponents write

~~~math
  V_m(I)=\ln\#\left\{\left(\sum_{a=0}^{m-1}\epsilon_a x^{ia}
                         \pmod p\right)_{i\in I}:
                                    \epsilon_a\in\{0,1\}\right\}.
~~~

Use $V_m(\varnothing)=0$. The bits are common to all coordinates. Choose $m$ with $m/n$ bounded below by a positive constant and $(m-1)\max I<n$. Define the losses

~~~math
 \begin{aligned}
      D_i&=S-\ln Y_{\lceil n/i\rceil}(x^i),
      \\ B_m(I)&=\sum_{i\in I}\ln Y_m(x^i)-V_m(I),
      \\ T_m(I)&=D(I)+B_m(I),\qquad D(I)=\sum_{i\in I}D_i .
 \end{aligned}                                                        \tag{1}
~~~

Every term is nonnegative. Let

~~~math
       M(I)=\max\left\{
          \max_{d\ge2}\#\{i\in I:d\mid i\},
          \ \max_{a>b\ge1}\#\{(i,k)\in I^2:i/k=a/b\}
                                                    \right\}.
~~~

The second maximum counts occurrences of one rational ratio, regardless of its presentation.

**Theorem 1.** For any fixed $I$ consisting of exponents coprime to six,

~~~math
       \boxed{T_m(I)\le (M(I)+o(1))Q.}                                \tag{2}
~~~

The same holds whenever $`\mathop{\mathrm{lcm}}(I)`$ acts injectively on the nontorsion roots at the minimum, as defined below. In particular, for pairwise coprime $I$ the coefficient is at most one. If the injectivity condition fails, removing at most one member of a pairwise coprime list suffices.

For example, for a fixed list of distinct primes at least five, $m=\lfloor n/\max I\rfloor$ gives

~~~math
  \sum_{i\in I}\ln\frac{Y_n(x)}{Y_{\lceil n/i\rceil}(x^i)}
       +\ln\frac{\prod_{i\in I}Y_m(x^i)}{\exp V_m(I)}
              \le (1+o(1))\ln\frac{Y_{n/2}(x)^2}{Y_n(x)} .
~~~

The [earlier progression bound (9)](additivity-at-every-power-after-a-first-collision.md#how-much-support-a-progression-can-miss) controls the first sum alone. A [variable length version](covering-a-cartesian-power-with-one-shorter-binary-word.md) allows every coordinate to use its full progression in a single tuple.

## Passage to a limiting array

Use the [ordinary lifting and power fiber estimates](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound). Let $P$ be the product of the nontorsion factors of the common polynomial at threshold $\ln\sqrt2$, with multiplicities. Put $H=\ln M(P)$ and $X=S-nH$. Let $G_i$ be the polynomial on the $i$-th powers of the roots with maximum multiplicities. In this proof $M(P)$ on a polynomial denotes Mahler measure. Write $U$ for the radial term $U(P)$ and $w_A$ for the angular vector of a polynomial $A$ in [the scalar product formulas (9)–(12)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess).

Begin on a multiplicatively closed set $\mathcal D$ of positive integers containing one and all positive divisors of its members. Suppose each fixed member eventually acts injectively on the distinct roots of $P$. One can always take the integers coprime to six by [fixed-exponent injectivity](the-size-of-a-power-fiber-at-arbitrary-exponents.md#excluding-first-collisions-at-every-fixed-exponent-with-least-prime-at-least-five). One may take all positive integers if no fixed first collision recurs. Here and throughout, any finite collection of fixed indices can be used simultaneously.

Pass to a subsequence on which the following limits exist for all indicated indices in $\mathcal D$,

~~~math
       u=\lim U/X,\qquad
       e_i=\lim\frac{\|w_{G_i}\|^2}{2X},\qquad
       c_{ik}=-\lim\frac{\langle w_{G_i},w_{G_k}\rangle}{X}
                               \quad(i>k).
~~~

The vectors have norm $O_i(\sqrt X)$ by the power rule and $U=O(X)$ by (9) there, so diagonal selection suffices. We have $e_1+u=1$ and $c_{ik}\ge0$ by coprimality at [distinct powers](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers) and the scalar product sign. The [joint count formula (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess) gives

~~~math
 \begin{aligned}
     Q&=X+o(X),\qquad \frac{D_i}{X}\longrightarrow e_1-e_i,
     \\ \frac{B_m(I)}{X}&\longrightarrow\sum_{\substack{i,k\in I\\i>k}}c_{ik},
     \\ \frac{V_m(I)-mH\sum_{i\in I}i}{X}
         &\longrightarrow |I|u+\sum_{i\in I} e_i-
                                 \sum_{\substack{i,k\in I\\i>k}}c_{ik}.
 \end{aligned}                                                       \tag{3}
~~~

Indeed the linear and radial terms cancel in the joint deficit. The angular term for the product is half the squared norm of the sum, up to $o(X)$. For $D_i$ the rounding costs at most $iH=o(X)$ since $\deg P=o(X)$ and $H\le s$. No stability at a future width is used.

## Nonnegative coefficients for exact divisors and ratios

**Theorem 2.** For the limiting array there are unique nonnegative coefficients $\lambda_d$ for $d>1$ in $\mathcal D$ and $\tau_{a,b,d}$ for $a>b$, $\gcd(a,b)=1$, $a,b,d\in\mathcal D$, here including $d=1$, such that

~~~math
 \boxed{\begin{aligned}
      e_i &= e_1-\sum_{d\mid i,\ d>1}\lambda_d,
      \\ c_{ka,kb} &=\sum_{d\mid k}\tau_{a,b,d},
      \\ \sum_d\lambda_d+\sum_{a,b,d}\tau_{a,b,d}&\le e_1\le1 .
 \end{aligned}}                                                        \tag{4}
~~~

The first line is the [positive divisor formula (4)](additivity-at-every-power-after-a-first-collision.md#a-positive-divisor-formula), now scaled by $e_1$. Taking lcms shows that every finite subsum of the $\lambda_d$ is at most $e_1$. In particular

~~~math
               e_*=\inf_{i\in\mathcal D}e_i=e_1-\sum_d\lambda_d .
~~~

For the second line let $\pi_k$ be angular pushforward by multiplication by $k$ on the circle. Its adjoint corresponds to substitution of $T^k$ into a polynomial. For fixed $a,b,k$ as in (4) we obtain, to within $o(X)$,

~~~math
 \begin{aligned}
   \langle w_{G_{ka}},w_{G_{kb}}\rangle
       &=\langle \pi_k w_{G_a},\pi_k w_{G_b}\rangle+o(X)
       \\ &=\langle w_{G_a},w_{G_{kb}(T^k)}\rangle+o(X)
       \\ &=\sum_{d\mid k}\langle w_{G_a},w_{C_{b,d}}\rangle+o(X),
 \end{aligned}
~~~

where $C_{b,d}$ is the product of the monic rotations of $G_b$ by roots of unity of exact order $d$. Indeed $G_{kb}(T^k)$ is the product of all the rotations by $k$-th roots, since $kb$ acts injectively. The $C_{b,d}$ are monic integral with degree $o(X)$, bounded log measure and angular excess $O_{b,d}(X)$ by the same recursive division as for the positive divisor formula.

Every $C_{b,d}$ is coprime to $G_a$. Otherwise their shared root raised to $d$ gives a shared root of $G_{ad}$ and $G_{bd}$. Thus each negative scalar product divided by $X$ is bounded below by $-o(1)$. Its limit exists by induction over divisors in the displayed identity with $k=d$. This proves the second line of (4), including nonnegativity. Both coefficient arrays are unique by the same induction. In particular every $c_{ik}$ is nondecreasing under common multiplication of both indices in $\mathcal D$.

## A single bound for all rational ratios

For each reduced ratio $a/b>1$ put $C(a,b)=\sup_{k\in\mathcal D}c_{ka,kb}$. By taking lcms in the second line of (4), $C(a,b)=\sum_d\tau_{a,b,d}$. We claim

~~~math
                      \sum_{a,b} C(a,b)\le e_* .                       \tag{5}
~~~

For any finite set $F\subset\mathcal D$, positivity of the squared norm of $\sum_{i\in F}w_{G_i}$ gives

~~~math
                   \sum_{\substack{i,k\in F\\i>k}}c_{ik}
                                        \le\sum_{i\in F}e_i .         \tag{6}
~~~

Fix a finite list $\mathcal R$ of distinct reduced ratios and $\epsilon>0$. Choose one $M\in\mathcal D$ with $`e_M\le e_*+\epsilon`$ and $c_{Ma,Mb}\ge C(a,b)-\epsilon$ on this list. Such an $M$ is obtained by taking an lcm of finitely many witnesses, using both monotonicities. Let $\mathcal P$ consist of all primes in the numerators and denominators of the list and take

~~~math
       F=\left\{ M\prod_{\ell\in\mathcal P}\ell^{z_\ell}:
                                     0\le z_\ell\lt K\right\}.
~~~

Every $e_i$ in $F$ is at most $`e_*+\epsilon`$. For a given $a/b$, the number of positive integers $t$ with $Mta,Mtb\in F$ is

~~~math
              \prod_{\ell\in\mathcal P}(K-v_\ell(ab))
                                      =(1-o(1))|F|
~~~

for $K$ larger than all displayed valuations, as $K\to\infty$. These pairs each contribute at least $C(a,b)-\epsilon$ in (6). The ordered pairs for distinct ratios are disjoint, and all uncounted contributions are nonnegative. Divide by $|F|$, let $K$ tend to infinity, and then let $\epsilon$ decrease to zero. This proves (5) for every finite subsum. Combining with the formula for $`e_*`$ gives (4). All limits for the original minima were taken before enlarging this finite set.

## The form of the total loss

By (3)–(4), for every fixed $I\subset\mathcal D$ the limiting total loss in (1) divided by $Q$ is exactly

~~~math
       \sum_{d>1}\lambda_d\,\#\{i\in I:d\mid i\}
       +\sum_{a,b,d}\tau_{a,b,d}\,
                   \#\{t\ge1:tda\in I,\ tdb\in I\}.                   \tag{7}
~~~

Each cardinality is at most $M(I)$, so (2) follows on the subsequence. The losses on the left in (1) are directly measurable. In particular $\lambda_d$ and $\tau_{a,b,d}$ can be recovered by divisor inversion from the limits of $D_i/Q$ and $`B_m(\{i,k\})/Q`$. No choice of a lift is required to read them.

To see the full scope of (2), suppose a violating sequence exists with $`\mathop{\mathrm{lcm}}(I)`$ acting injectively. If some fixed exponent fails injectivity infinitely often, pass to a further subsequence with a fixed first collision. Then [additivity after a first collision (1)](additivity-at-every-power-after-a-first-collision.md#statement) gives $B_m(I)=o(X)$, and the divisor formula on this lcm gives (2) for the remaining loss. Otherwise every fixed integer eventually acts injectively and we can use $\mathcal D=\mathbb N_{\ge1}$, giving a contradiction by (7). For a pairwise coprime list the divisibility counts are at most one and a ratio bigger than one uniquely determines its two entries since they are coprime. The at-most-one deletion follows from [uniqueness of the first collision](uniqueness-of-the-first-colliding-exponent.md#statement), by deleting the index containing its least prime if necessary. This proves Theorem 1.

## Consequences for joint readings

For any $I$ as in Theorem 1 with injective lcm, (2)–(3) give

~~~math
       V_m(I)\ge mH\sum_{i\in I}i+
                       (|I|-M(I)-o(1))X .                             \tag{8}
~~~

Indeed the difference of the two leading terms in the single reading at widths $\lceil n/i\rceil$ and $m$ is $(n-mi)H+o(X)$ by the same joint count formula. Summing proves the claim. At $m=n$ the same argument applies on the nonexceptional indices specified by [the simultaneous stride theorem](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths). In particular a fixed set of $k$ primes at least five gives at least $(k-1-o(1))X$ above the entire linear term, without any congruence conditions between the primes.

For $`I=\{1\le i\le R:\gcd(i,6)=1\}`$ we have $M(I)\le R/15+O(1)$ and $|I|=R/3+O(1)$. A nontrivial divisor must be at least five, and for a reduced ratio $a/b>1$ the numerator must be at least five. The remaining multiplier is coprime to six and at most $R/5$ in either case. Thus in (8) at least a fraction $4/5$ of the possible $|I|X$ survives in the lower limit as first the minimizing indices and then $R$ go to infinity.

Finally, if $I$ is pairwise coprime and the lcm acts injectively, then for every $i\in I$ consider the largest loss of adding that reading **after any of the others**,


~~~math
       R_i=\max_{J\subseteq I\setminus\{i\}}
         \big(\ln Y_m(x^i)+V_m(J)-V_m(J\cup\{i\})\big).
~~~

By (3) the expression inside the maximum divided by $X$ tends to the sum of the corresponding pair costs incident to $i$, which are nonnegative. Thus $\sum_{i\in I}R_i=2B_m(I)+o(X)$. The same equality holds in the first-collision case since all these pair and joint costs are $o(X)$. We get

~~~math
           \sum_{i\in I}(D_i+R_i)\le(2+o(1))Q.
~~~

For any fixed tolerance $\eta>0$ this leaves at most $(2+o(1))/\eta$ indices with a cost exceeding $\eta Q$, independently of the size of the fixed list.

These bounds concern the whole array of fixed powers. The convergence of the series over the original widths in [the first-doubling test](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) remains open.
