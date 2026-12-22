# Higher moments of the product multiplicity at a decrease

## A sharp concentration bound at the original prime

Take $n=2^j$ and minimize the number of ordinary binary sums over $n$-bit primes $p$ and multipliers $x$ of order at least $n$. For each minimizing pair use

~~~math
 B=\sum_{i=0}^{n-1}\{0,x^i\},\qquad C=B+x^n B,\qquad
 S=\ln |B|,\quad s=S/n,\quad Q=2S-\ln|C|,\quad L=\ln(1/s).
~~~

Suppose uniform exponential growth fails. There are infinitely many $j$ with $s\to0$ and

~~~math
                Q\gg\max\left\{\frac{S}{j(\ln j)^2},
                                \frac{n(\ln j)^3}{j^4}\right\}        \tag{1}
~~~

on which the following assertions hold for **every** minimizing pair.

For arbitrary $`u,v\in\mathbb F_p`$ let $r(w)$ count the ordered pairs from $B^2$ giving $(a-u)(b-v)=w$. For each fixed integer $k\ge2$,

~~~math
       \boxed{\displaystyle
       \sum_{w\ne0}r(w)^k
          \le \exp\left(2S+O_k\left(Q\frac{\ln(2+L)}{L}\right)\right).} \tag{2}
~~~

This gives the leading exponent of the concentration function of a nonzero product, at the scale of a single two-block loss. Take $a,b$ independent uniform on the **distinct** elements of $B$. For every fixed $`0<\lambda\le1`$, uniformly in the translations,

~~~math
  \boxed{\displaystyle
     \max_{\substack{E\subseteq\mathbb F_p^\times
                      \\ |E|\le\exp(2S-\lambda Q)}}
       \Pr((a-u)(b-v)\in E)
          =\exp(-\lambda Q+o(Q)).}                                    \tag{3}
~~~

For example one may take $\lambda=1$, so the permitted cardinality is exactly $`|C|`$. Even with no restriction on the target beyond cardinality, a proportion at least $\exp(-(1-\epsilon)Q)$ for a fixed $\epsilon>0$ would contradict (3). Thus the following finite lower bound suffices for uniform growth. Fix $`0<\epsilon<1`$ and $`s_0>0`$. At each sufficiently large $j$ where all minimizers have $`s<s_0`$ and $Q\ge S/(j(\ln j)^3)$, find one minimizing pair, translations and a target of size at most $`|C|`$ catching at least $\exp(-(1-\epsilon)Q)$ of the pairs. It suffices to do this for some choice of $`\epsilon,s_0`$.

The [previous estimate (1)](../2026-12-19/how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#the-test-in-the-prime-field) used a second moment and gave exponent $-Q/2+o(Q)$ for an affine copy of $C$. The new upper bound $-Q+o(Q)$ still holds for an affine copy of $`b_0 C`$ with $`b_0`$ a positive integer satisfying $`\ln b_0=o(L)`$, now including zero. Indeed the [enlarged digit bound in that proof](../2026-12-19/how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#from-cardinalities-to-the-probability) gives $`\ln |b_0 C|\le2S-Q+o(Q)`$.

To deduce (3) from (2), Hölder bounds the log probability above by $`-(1-1/k)\lambda Q+o_k(Q)`$ for each fixed $k$. Then take $k$ arbitrarily large. This argument also works with an $o(Q)$ error in the log size and with zero included, since $Q\le S$ and the zero product has probability at most $2e^{-S}$. For the lower bound, if there are fewer occupied nonzero values than the permitted size take all of them. Otherwise take the permitted number rounded down, each having at least one representation. Here $Q\to\infty$.

The main issue is controlling the number of splittings of an ideal **on average over the readings**. A worst-case divisor bound can lose order $S/\ln n$, larger than the loss we are measuring. We also need control of the different generators of a fixed ideal and of the primes of bad reduction of the power basis.

## Which widths are used

Use exactly the [selection (3) and transfer (4)](../2026-12-19/how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#selecting-a-decrease-with-control-of-its-entire-future) with $j=i+1$. It gives (1), $s\to0$ and a nontorsion unit $\alpha$ reducing to $x$ whose native binary count is minimal over all nontorsion units at this width. We identify $B$ with the native set when working in $K=\mathbb Q(\alpha)$. Put $d=[K:\mathbb Q]$, $P$ the minimal polynomial, $`H_0=\ln M(P)`$, $O=\mathbb Z[\alpha]$ and $\mathcal O$ the maximal order. The two-block count also transfers. We have

~~~math
 \begin{aligned}
       Q&\ll n/j,\qquad d\ll Qs^{1/3}/L,\qquad H_0\le s,
       \\ W&=S+d\ln(2n)=o(n),\qquad d\ln(2+W/d)=o(S).
 \end{aligned} \tag{4}
~~~

Indeed $`Q\le2n(t_j-t_{j+1})`$ at the native minimum rate $`t_j=s`$, and $`t_j-t_{j+1}\le1/(j-1)`$ by selection. For the degree bound use [the short-width estimate (8)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) with the full gcd $F$ of the minimizing lattice at threshold $\ln\sqrt2$ in the native relation lattice. With $H=\ln M(F)$ the [two-block theorem (1)–(3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives

~~~math
      0\lt H_0\le H\le s,\qquad X=S-nH\ll Q,\qquad
                        f=\deg F\ll Q/L.
~~~

In particular $d/S\ll s^{1/3}\min(1,1/(js))/L\ll j^{-1/3}$, which proves the last estimate in (4). All constants below are independent of the field. Write $\eta=\ln(2+L)/L$.

## A bound for the ideal sum

For this field we have the following uniform bound, for $`0<\delta\le1`$,

~~~math
                  \ln\zeta_K(1+\delta)
                       \le \ln(1/\delta)+O(d).                       \tag{5}
~~~

Here is a proof using only the real axis to the right of one. The discriminant satisfies $`\ln|\Delta_K|\le d\ln d+2(d-1)H_0`$ by applying Hadamard to the conjugate Vandermonde matrix. For $`1<\sigma\le2`$ the [completed zeta product and logarithmic derivative](https://people.math.harvard.edu/~elkies/M229.09/disc.pdf#page=2) give

~~~math
            -\frac{\zeta_K'}{\zeta_K}(\sigma)
                   \le\frac1{\sigma-1}+O(d\ln(2d)).
~~~

Indeed the real parts of the paired terms $1/(\sigma-\rho)$ for the nontrivial zeros are nonnegative. The pole at zero and the gamma derivatives contribute $O(d)$ and the discriminant term is $`\tfrac12\ln|\Delta_K|`$.

Take $`\delta_0=1/\ln(2d)`$. The [Vandermonde estimate for small prime ideals (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit) gives $O(d)$ prime ideals of norm at most $\sqrt d$. They contribute $O(d)$ to $`\ln\zeta_K(1+\delta_0)`$. Every other term of its log Euler product is bounded by the corresponding term of the negative logarithmic derivative times $2/\ln d$. Thus $`\ln\zeta_K(1+\delta_0)\ll d`$ as well. Monotonicity to the right and integration of the derivative inequality to the left prove (5).

Let $\tau(\mathfrak b)$ count the integral ideal divisors of a nonzero integral ideal in $\mathcal O$. For each fixed integer $l\ge1$,

~~~math
       \sum_{\ln N\mathfrak b\le S}
           \frac{\tau(\mathfrak b)^l}{N\mathfrak b}
                     \le\exp(O_l(d+\ln(2+S))).                        \tag{6}
~~~

Use (5) with $\delta=1/(1+S)$ and dominate the Dirichlet series by $`\zeta_K(1+\delta)^{2^l}`$. Locally, a list of $l$ integers between zero and $a$ is encoded by the counts of the $2^l$ subsets of slots exceeding each of the thresholds $0,\ldots,a-1$. These counts sum to $a$, giving the required coefficient inequality.

We will also use a worst-case estimate, for $\ln N\mathfrak b\ll n$,

~~~math
           \ln\tau(\mathfrak b)
                \ll n^{0.95}+\frac{\ln N\mathfrak b}{\ln n}.         \tag{7}
~~~

When $d\le\sqrt n$ there are at most $d n^{1/4}$ primes of norm at most $n^{1/4}$. When $d>\sqrt n$, the same Vandermonde argument just cited gives $O(d^{3/4})$ primes of norm at most $d^{1/4}$. In detail the log norm of the product of $1-\alpha^k$ with multiplicities $J-k$ for $`1\le k<J`$, $J=\lceil4\sqrt d\rceil$, is $O(dJ\ln J+J^3)$, while each such prime contributes $\gg J^2\ln d/d^{1/4}$ from multiples of one less than its norm. The primes on either small list cost at most $O(n^{3/4}\ln n)$ in log divisor count. Every other prime factor costs at least $(\ln n)/8$ in log norm, and at most $\ln2$ per occurrence in log divisor count. This proves (7). By (1) and the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) giving $`s\ge h_n\gg(\ln j/j)^3`$, $n^{0.95}+\ln(2+S)=o(Q/L)$.

## Reducing modulo arbitrary ideals without losing the index of the order

For part of the argument we will need an ideal $\mathfrak c$ of the maximal order which accounts for all possible loss in the reduction of $B$. Assume for this section that

~~~math
                         Q\le SL/\ln n .
~~~

Then $d\ln(2n)=o(S)$ by (4). Also $`nH_0\sim S`$. Indeed the native upper bound $`S\le nH_0+O(d\ln(2n))`$ follows by packing in the embedding box with radii $`n\max(1,|\sigma\alpha|)^n`$ using the nonzero integral norm of differences. Hence $P$ occurs just once in $F$.

We claim there is a nonzero integral ideal $\mathfrak c$ with

~~~math
     \ln N\mathfrak c\ll Q+d\ln(2n),\qquad
                          \ln\tau(\mathfrak c)\ll Q/L,               \tag{8}
~~~

such that for every nonzero integral ideal $\mathfrak a$ in $\mathcal O$ and every coset,

~~~math
   \ln\max(1,|B\cap(z+\mathfrak a)|)
         \le S-\min\left(S,\ln N\frac{\mathfrak a}
                                {\gcd(\mathfrak a,\mathfrak c)}\right)
                         +O(\eta Q).                                 \tag{9}
~~~

The gcd of two ideals is their sum. We construct $\mathfrak c$ using one short integer relation with a simple root. Let $m=\lceil A Q/s\rceil$ with a sufficiently large fixed $A$, eventually below $n$ since $L=O(\ln j)$. The [earlier support estimate (5)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) gives

~~~math
         S_m(\alpha)\le mH+O(Q)<2mH_0 ,
~~~

where $`S_m(\alpha)`$ denotes the native log support. Thus the gcd of the minimizing rows at the same threshold in width $m$ has measure in logs at most $`S_m(\alpha)/m<2H_0`$. It contains $P$ simply. There is an integral row $`A_0`$ in the minimizing lattice with $`A_0'(\alpha)\ne0`$ and coefficient one-norm $O(m^{3/2})$. Indeed the [short spanning vectors](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#extending-the-threshold-at-small-degree) have this norm by the quotient determinant bound and size reduction. If the derivative vanished for all of them the gcd would contain $P^2$. By nesting $`F\mid A_0`$.

Put $`\mathfrak c=(A_0'(\alpha))`$. Its log norm is at most $`mH_0+O(d\ln(2m))`$ by applying the coefficient bound at each embedding. Equation (7) proves the second bound in (8).

To prove (9) apply the [all-ideals fiber bound (1)](../2026-12-19/all-ideals-at-a-single-slow-binary-word.md#statement) to the contraction $\mathfrak a\cap O$. With $\pi$ the map of $O$ into $\mathcal O/\mathfrak a$, we need a lower bound on

~~~math
             S_G+\ln|\pi(G(\alpha)O)|
~~~

for every monic $G\mid F$, where $`S_G`$ is the log number of binary remainders modulo $G$ at width $n$. If $P\mid G$ then $`S_G\ge S`$. Otherwise $`PG\mid A_0`$ and $\mathfrak c\subseteq G(\alpha)P'(\alpha)\mathcal O\subseteq G(\alpha)O$. For the second inclusion recall that $P'(\alpha)\mathcal O\subseteq O$. Indeed for $\beta\in\mathcal O$ the polynomial

~~~math
             \sum_{\sigma}\sigma(\beta)\frac{P(T)}{T-\sigma(\alpha)}
~~~

has rational integral coefficients by invariance and integrality, and takes the value $\beta P'(\alpha)$ at $\alpha$. It follows that $\pi(G(\alpha)O)$ contains the image of $\mathfrak c$, whose size is the norm in (9). This proves (9) with no restriction on residue orders.

## Uniform divisor moments after clearing a translation

Take $`u_0=b/a\in K`$ with $a,b\in\mathcal O$, $a\ne0$, and write

~~~math
       \mathfrak h=(a,b),\qquad
       I_y=(ay-b)/\mathfrak h\quad (y\in B,\ y\ne u_0).
~~~

Here $(ay-b)$ denotes a principal ideal. Suppose $`\ln N I_y\le C W`$ throughout for an absolute $C$. For each fixed $l\ge1$ we have

~~~math
              \sum_{y\ne u_0}\tau(I_y)^l
                          \le\exp(S+O_l(\eta Q)).                    \tag{10}
~~~

If $Q>SL/\ln n$, then $W/\ln n\ll Q/L$ by (4), so (7) suffices pointwise. Otherwise use (8)–(9). Strip off $`\gcd(I_y,\mathfrak c)`$ to leave $`J_y`$. The stripped divisor costs $`\exp(O_l(Q/L))`$ by (8).

For an ideal $\mathfrak b$ let $`\mathfrak c_{\mathfrak b}`$ be the part of $\mathfrak c$ supported at the primes of $\mathfrak b$, with their full exponents in $\mathfrak c$. If $`\mathfrak b\mid J_y`$ then $`\mathfrak b\mathfrak c_{\mathfrak b}\mid I_y`$. All such $y$ lie in one coset modulo $`\mathfrak b\mathfrak c_{\mathfrak b}`$. Indeed each $`I_y`$ is coprime to $(a)/\mathfrak h$, and subtracting two entries gives the claimed congruence. Thus by (9) when $\ln N\mathfrak b\le S$,

~~~math
        \#\{y:\mathfrak b\mid J_y\}
                   \le \exp(S+O(\eta Q))/N\mathfrak b .
~~~

Here $W=(1+o(1))S$. Factor $`J_y`$ into a bounded number of divisors of log norm at most $S$ and a bounded number of individual larger primes. One can group the smaller primes greedily, since the log norms of each two consecutive finished bins together exceed $S$. By submultiplicativity, for some fixed $l'$ depending on $l,C$,

~~~math
     \tau(J_y)^l\ll_l
         \sum_{\substack{\mathfrak b\mid J_y\\\ln N\mathfrak b\le S}}
                                             \tau(\mathfrak b)^{l'} .
~~~

Indeed take the largest divisor count among the bounded number of bins and raise it to $l$ times an upper bound on their number. Sum over $y$ and apply (6) and the coset estimate. This proves (10).

## Uniform moments of the number of generators

For a translation as above suppose in addition that the degree-weighted absolute logarithmic heights of all nonzero $`y-u_0`$ are $O(W)$. Let $`Z_y`$ be the number of $w\in B$ with $`w\ne u_0`$ and $`I_w=I_y`$. We claim

~~~math
                 \sum_{y\ne u_0}Z_y^l
                         \le\exp(S+O_l(\eta Q))                       \tag{11}
~~~

for every fixed positive integer $l$.

The ratios $`(w-u_0)/(y-u_0)`$ are units in $\mathcal O$ of degree-weighted height $O(W)$, using $d$ as degree throughout. There are at most $\exp(O(d\ln(2+h/d)))$ units of height at most $h$. Indeed the absolute values of their log moduli sum to at most $2h$. Record the integer parts and signs using $\exp(O(d\ln(2+h/d)))$ choices by counting compositions. Within one box divide by one representative. The quotients are algebraic integers with all moduli bounded by $e$, so packing by the nonzero integral norm of differences gives at most $(1+2e)^d$ choices.

Expand the moment as a sum over $l$ units. If their maximum height is in $[a,a+1)$, the unit with that height requires the starting point $y$ to belong to an affine intersection of $B$ with a dilate. By the [native height bound (1)](../2026-12-19/common-losses-at-several-native-dilates.md#the-bound-for-ordinary-binary-sums) at one slope, there are at most

~~~math
                    e^{O(f)}+\exp(S-a+O(\eta Q))
~~~

possible starting points for that tuple. The contribution of the first term over all tuples is at most $`\exp(O_l(f+d\ln(2+W/d)))=\exp(o(S))`$ by (4). For the second term use

~~~math
       \sum_{a\ge0}\exp\big(O_l(d\ln(2+(a+1)/d))-a\big)
                                  \le\exp(O_l(d)),
~~~

by absorbing $a/2$ into the negative exponent at large $a/d$. This proves (11).

## Lifting two translations at once

If all nonzero products have at most two representations, (2) follows immediately. Otherwise choose three different pairs $`(y_i,z_i)`$ with the same nonzero product after translation in the prime field. They are not collinear there. A line meets a translated hyperbola of nonzero product in at most two points, by substitution or by fixing the first coordinate.

Subtract the equality for the first pair from the other two. This gives two independent linear equations in the translations,

~~~math
      (z_i-z_1)u+(y_i-y_1)v=y_i z_i-y_1 z_1\qquad(i=2,3).
~~~

Use the native representatives of every entry. Solving by determinants gives $`u_0=b/a`$, $`v_0=c/a`$ in $K$, where $a,b,c\in O$ and $a$ is nonzero at the reducing prime. These translations reduce to $u,v$. Write $`R_\sigma=n\max(1,|\sigma\alpha|)^n`$ so that $`\sum_\sigma\ln R_\sigma\le W`$. We have

~~~math
       |\sigma a|\ll R_\sigma^2,\qquad
       |\sigma b|+|\sigma c|\ll R_\sigma^3 .
~~~

Thus (10) and (11) apply to each translation. Indeed the cleared nonzero entries have log absolute norm $O(W)$, and the height of the quotient is at most the sum over the embeddings of log maxima of the cleared numerator and denominator, since they are integral. Moreover **every** coincidence of products lifts at these same centers. The difference of the cleared products has log absolute norm at most $6W+O(d)=o(n)$ if nonzero, but its reduction is zero, forcing divisibility of that norm by $p$. This is impossible.

## Counting many representations

Fix a nonzero product with at least one representation. All its representations give the same integral ideal $`\mathfrak J=I_y I'_z`$, using primes on the notation for the second translation. Group the representations by their first ideal. There are at most $\tau(\mathfrak J)$ groups. Each group containing $(y,z)$ has size at most $`Z_y`$, since $y$ determines $z$ at a fixed nonzero product. The inequality for the $k$-th power of a sum therefore gives

~~~math
  r(w)^k\le \sum_{(y,z)\ {\rm giving}\ w}
            \tau(I_y)^{k-1}\tau(I'_z)^{k-1}Z_y^{k-1}.
~~~

Sum over products, bound by the sum over all pairs with nonzero entries, and apply Cauchy–Schwarz in the first variable and (10)–(11). This proves (2).

It remains to force concentration beyond (3) at the selected minima. The bound for arbitrary targets describes the full leading exponent, including what is attainable just by taking represented products. A proof of uniform growth by this route needs a saving of fixed positive size in that exponent or control of the smaller errors.

## Products of several sparse progressions

There is a consequence for the original stride experiment. Fix an integer $b\ge2$. At the selected widths take any nonempty $`U_1,\ldots,U_b\subseteq B`$ and write

~~~math
        T_i=S-\ln|U_i|,\qquad
        \mathcal P=\prod_{i=1}^b (U_i\setminus\{0\}) .
~~~

The product denotes a set of residues. If $`\sum_i T_i=O(Q)`$ and each $`U_i`$ has at least two elements, then

~~~math
       \boxed{\displaystyle
         \ln|\mathcal P|=\sum_i\ln |U_i|+o(Q).}                       \tag{12}
~~~

For $b=2$ one may also translate each set independently before deleting zero. In particular take $`U_i=Y_{\lceil n/q_i\rceil}(x^{q_i})`$ for any strides $`q_i`$, even depending on the input. No simultaneous preservation of degree is required here.

To prove this, (2) extends to the multiplicity $`r_b(w)`$ of a product of $b$ nonzero readings with no translations, with $bS$ in place of $2S$ and constants also depending on $b$. Indeed every product coincidence lifts by (4) since $b$ is fixed. For a fixed product ideal the number of ordered splittings into $b$ ideals is at most $\tau(\mathfrak J)^{b-1}$ by specifying the first $b-1$. In each group the multiplicity is bounded by $`\prod_i Z_{y_i}`$. Thus

~~~math
      \sum_{w\ne0}r_b(w)^k
         \le \left(\sum_{y\ne0}\tau((y))^{(b-1)(k-1)}
                                          Z_y^{k-1}\right)^b
         \le \exp(bS+O_{b,k}(\eta Q))
~~~

by (10)–(11) at center zero. For (12) the number of tuples from the restricted sets is at least $`\exp(bS-\sum_i T_i-b\ln2)`$. Apply Hölder on their product set as in (3). The log size is at least $`bS-\frac{k}{k-1}\sum_i T_i-O_{b,k}(\eta Q+1)`$. Letting $k$ be arbitrarily large proves (12).

For two progressions let $`T(q)=S-\ln |Y_{\lceil n/q\rceil}(x^q)|`$. The following estimate holds even without an upper bound on their losses. For independent draws uniform on the distinct values of each set, the fraction of all input pairs whose product lies in any given affine image of $`b_0 C`$, $`\ln b_0=o(L)`$, is at most

~~~math
       \boxed{\displaystyle
           \exp\big(-(Q-T(q)-T(r))_++o(Q)\big).}                     \tag{13}
~~~

Indeed for the unconditioned pair from $B^2$ the probability is at most $\exp(-Q+o(Q))$ by (3) and its proof. Restricting the inputs can cost at most $\exp(T(q)+T(r))$. In particular, if a proportion $\exp(-o(Q))$ fits, then the **sum of the two stride losses in nats is at least $(1-o(1))Q$**. The strides can coincide, or one can be one. The assertion also allows translating either input set. Establishing the requisite containment or a discrepancy in (12) remains open.

## Approaching the full loss at one stride

There is an amplification of (13) in which the **same** progression is used $b$ times. Put $`C_b=Y_{bn}(x)`$ at the original prime. For any fixed $b\ge2$,

~~~math
                 \ln |C_b|\le bS-(b-1)Q+o_b(Q).                      \tag{14}
~~~

Indeed put $I=(B-B)\cap x^n(B-B)$. A largest fiber of addition on $B\times x^nB$ has at least $e^Q$ elements, so $`|I|\ge e^Q`$ by subtracting a fixed representation. Choose one representation $`(y_0,\ldots,y_{b-1})`$ of each element of $`C_b`$, with $`y_i\in x^{in}B`$. Independently choose $`v_i\in x^{in}I`$ for $`0\le i<b-1`$ and take $`v_{-1}=v_{b-1}=0`$. Send the data to

~~~math
                  (y_i+v_i-v_{i-1})_{0\le i\lt b}.
~~~

Summation recovers the chosen representation, then the successive differences recover all $`v_i`$. The $i$-th entry lies in $x^{in}(3B-2B)$, where $3B,2B$ denote repeated sums. This last signed set has log size $S+o(Q)$ by the [digit estimate (25)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and reduction. Counting proves (14), including when different longer words coincide modulo $p$.

Draw $b$ independent entries from the nonzero values on a single stride $q$. For any affine image of $`C_b`$ the probability their product belongs to that image is at most

~~~math
          \boxed{\displaystyle
               \exp\big(-((b-1)Q-bT(q))_++o_b(Q)\big).}               \tag{15}
~~~

Use the full nonzero product moment above and Hölder at the cardinality from (14), then restrict to the stride at a cost at most $\exp(bT(q)+b\ln2)$. The moment order can be taken arbitrarily large after $b$ is fixed. The estimate is simultaneous in the stride and the affine image.

For instance if $T(q)\le(1-\delta)Q$, any fixed integer $b>1/\delta$ forces exponential decay in $Q$ in (15). To rule out the selected minima it would suffice to find such a stride and an image catching a fraction $\exp(-o(Q))$ for this fixed $b$ at every sufficiently late width satisfying the cutoffs. This is a lower bound on an ordinary finite product count. No such lower bound is proved here.
