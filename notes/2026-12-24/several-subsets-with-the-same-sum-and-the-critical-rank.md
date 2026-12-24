# Several subsets with the same sum and the critical rank

## A transition at every integer order

Take nontorsion algebraic units $\beta$ of degree $D$ with $H=\ln M(\beta)\to0$. Write $L=\ln(1/H)$. Assume the expanding log masses are tight. This means that for each $\epsilon>0$ one can select a bounded number of expanding conjugates with the sum of their positive log moduli at least $(1-\epsilon)H$, uniformly eventually. This includes the case of Salem numbers if they can tend to one.

Fix an integer $d\ge2$. Use the first $n$ powers and choose

~~~math
             r\sim K nH^d,\qquad D\ln(20n)=o(r),\qquad 0\lt K<\infty .
~~~

Put $N=\binom nr$. Call a subset admissible if it contains no nonempty subset of at most $d$ positions whose powers sum to zero. Let $B(A)$ count the admissible $r$-subsets of the same sum as $A$, and put $B(A)=0$ for inadmissible $A$. All subsets are admissible when $\beta$ has a positive real conjugate, and also for $d\le5$ at sufficiently small measure by the [short exclusions](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order). At larger orders we also estimate the largest unfiltered class when a short positive zero sum occurs.

With $A$ uniform on **all** $N$ subsets and $\theta$ any fixed real number, set

~~~math
       Q=K\left(\frac{d}{d-1}\right)^d,\qquad
       \Psi(x)=\begin{cases}
             0& x\le1,\\ \ln x-1+1/x& x>1 .
              \end{cases}
~~~

Then

~~~math
          \boxed{\displaystyle
          \frac1r\ln\mathbb E B(A)^{d-1+\theta/L}
                        \longrightarrow\Psi(Q e^\theta).}            \tag{1}
~~~

Equivalently the numerator before taking the logarithm is the sum of the powers $d+\theta/L$ of the admissible class sizes divided by $N$. At $\theta=0$ this counts ordered $d$-tuples of admissible subsets of the same sum, divided by $N$. For a uniform such tuple $`A_1,\ldots,A_d`$,

~~~math
     \boxed{\displaystyle
       1-\frac{|\bigcap_{i=1}^d A_i|}r,\qquad
       \frac{\ln B(A_1)}{rL}
               \ \longrightarrow\ (1-1/Q)_+}                         \tag{2}
~~~

in probability, with exponentially small exceptional probability in $r$ at any fixed tolerance. Thus for three subsets the transition is at $K=8/27$, and for four it is at $81/256$. The [case of two subsets](the-size-of-a-fiber-seen-from-a-collision.md) has $K=1/4$.

The assertions apply unchanged in the original prime cycle along [arbitrarily long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list), since the norm of any nonzero subset difference is at most $e^{nH}n^D$. We will use the same sequence for different fixed $d$ by taking the widths sufficiently large. The theorem is conditional on the indicated small measures. It does not construct such a sequence.

## The primitive count for a simplex

Let $E$ be a nonempty conjugation-invariant set of at most $m$ distinct expanding conjugates of one algebraic number, $`h=\sum_{z\in E}\ln|z|`$. Let $`\omega_1,\ldots,\omega_d`$ be unit vectors in $\mathbb R^{d-1}$ forming a regular simplex centered at zero. The only dependence up to scaling is $`\sum \omega_i=0`$. Count multisets of $k$ labeled terms $`\omega_i X^j`$ with integer exponents, identifying common translations. Require their sum to vanish on $E$ and no proper nonempty submultiset to vanish there. Write $`C_k(E)`$ for the count, allowing repeated exponents.

**Lemma.** For every fixed $d,m,\epsilon>0$ in the above ranges, uniformly over those sets and all $k\ge2$, as soon as $h$ is sufficiently small,

~~~math
     \boxed{\displaystyle C_k(E)\le C_{d,m,\epsilon}
                  \left(\frac{d(1+\epsilon)}{(d-1)h}\right)^{k-2}.}  \tag{3}
~~~

The factor $d-1$ comes from using all $d-1$ independent differences simultaneously. We detail the changes in the [simultaneous conjugate proof](primitive-returns-at-several-expanding-conjugates.md#coordinates-for-simultaneous-evaluation).

### The coordinates and the Fourier bound

Use the subsequence construction (2)–(5) of that proof. Vanishing here means that the sums of powers for the $d$ labels are all equal, so vanishing at one conjugate implies vanishing at every other one. In particular discarding roots of vanishing relative weight preserves primitivity. Use the resulting real space $V$, vectors $v$, actions $`U_h,A_h(s)`$, limiting generators $T$, limiting group $G$ and flow $A(s)$. Use their direct sums on $V\otimes\mathbb R^{d-1}$, writing the same symbols for the actions. The steps are now $`v\otimes \omega_i`$. The bound on the radial derivative of log norm still holds, by averaging the derivative over the orthogonal components with their squared lengths as weights. The phase averaging assertion (3) there still holds by the same Fourier approximation on the original group.

Put $`W=Uv\otimes \omega_I`$, where $U$ is Haar on $G$ and $I$ is independent uniform on $[1,d]$. Use the complex characteristic function $\chi(\xi)=\mathbb E e^{\mathrm i\langle\xi,W\rangle}$. We claim that the [Fourier estimates (6) and (7)](primitive-returns-at-several-expanding-conjugates.md#the-fourier-estimate) hold for the full range

~~~math
                               0<\gamma\lt d-1 .
~~~

Indeed in those formulas use

~~~math
     \widehat R_t(\xi)
      =\widehat f_0(\xi)\chi(\xi)
          \exp\left(\gamma\int_0^t\chi(A(s)^*\xi)\,ds\right),
                           \qquad f_0(x)=e^{-|x|^2}.
~~~

The Poisson representation holds for these marks by the same ordered-time integration, since no sign symmetry is needed for the independent Haar rotations.

Let $`V_a`$ denote the subspace in the original $V$ at real growth rate $a$, of real dimension $`d_a`$, and let $`L_a`$ be the corresponding part of the cyclic span of $v$, so that $`\sum_a a d_a=1`$. For a single $i$ apply the unit interval bound (8) there to the projection of $\xi$ onto the copy $`V\otimes \omega_i`$. Take $\delta>0$ sufficiently small. Summing the intervals and using the weights $`a d_a`$ exactly as in that proof, the real part of the exponent is at most

~~~math
      C+\frac{\gamma}{d}\sum_i\sum_a\frac{a}{a-\delta}
          \int_G\sum_{j=1}^{d_a}
             \ln^+\frac1{|\langle \xi, U w_{a,j}\otimes \omega_i\rangle|}
                  \,dU,                                                \tag{4}
~~~

where $`w_{a,j}`$ form a unit basis of $`V_a`$ chosen in the union of the spaces $`U L_a`$. This is a bound for a complex exponential as the unit interval estimate controls the absolute value of its oscillatory integral.

Delete a uniformly random one of the $d$ simplex vectors. The sum over the $d$ labels in (4) is $d/(d-1)$ times the expected sum over the survivors. They form a basis of $\mathbb R^{d-1}$. By Jensen in this choice and $U$, the absolute value of the exponential factor is bounded by $C$ times an average of

~~~math
       \prod_{a,j,\ i\ {\rm surviving}}
          \max\left(1,|\langle \xi,U w_{a,j}\otimes \omega_i\rangle|^{-\rho}\right),
          \qquad
          \rho=\max_a\frac{\gamma a}{(d-1)(a-\delta)}<1 .
~~~

These products are in $L^p$ against a Gaussian for some $p>1$, uniformly over the finitely many choices and the common rotation, by a linear change of coordinates and $`p\rho<1`$. The same holds with polynomial factors. For the difference of the exponents between $u$ and $t\ge u$, use the strip
$`|\langle \xi,U v\otimes \omega_i\rangle|\le e^{-c_0 u/2}`$
separately at each $U,i$ in the [proof of (7)](primitive-returns-at-several-expanding-conjugates.md#the-spanning-argument). The exponential decay in Gaussian $L^{p/(p-1)}$ persists after averaging. The inequality $`|e^z-e^w|\le|z-w|\max(e^{\Re z},e^{\Re w})`$ gives the desired exponential decay of $`\|\widehat R_t-\widehat R_u\|_1`$.

### Passing to discrete exponents

The continuous operator now takes the form

~~~math
          T_*f(x)=\sum_{i=1}^d\int_0^\infty\int_G
                     f(UA(s)x+v\otimes \omega_i)\,dU\,ds .
~~~

For each $c>d/(d-1)$ choose $`d/c<\gamma<d-1`$. Apply the [resolvent calculation](primitive-returns-at-several-expanding-conjugates.md#the-count) to $`\sum_{j\ge0}(\gamma/d)^j T_*^j f_0`$. The bounds just proved give precisely the same logarithmic bound at zero and decay faster than every power at infinity. The term of order one gives the matching lower bound at zero since the steps have unit length. Adding a sufficiently small multiple of a sufficiently high inverse power of $`1+|x|^2`$ gives a positive function $f$ with $`T_* f\le cf`$ and the radial estimates used there. No evenness is required.

Consequently a continuing transition between two consecutive leaf children at a vertex of the replacement tree costs at most $c'/h$ for any $c'>c$, after cutting off at a fixed small norm $\eta$ and taking $h$ small. This includes summing over the next label. For the transitions adjacent to an internal child use the general gap estimates in that proof, allowing all $d$ labels if the new child is a leaf. A terminal gap costs $C(h+\eta)/h$, improved to $C$ at the root. At each vertex the initial leaf can be assigned any of $d$ labels, costing a bounded factor per vertex. A subtree already specifies its labels and orientation. Normalize partial sums with the first exponent of the last processed child, then use the first exponent of the whole vertex for its output. Thus there is no independent rotation choice at an internal gap.

For $l$ internal vertices, the resulting bound per plane tree is

~~~math
       C h^{-(k-2)}(c')^{k-1}
           \left[C(h+\eta)\ln^4(2/\eta)\right]^{l-1}.
~~~

The extra constants per internal vertex have been absorbed in $C$. The sum over trees costs at most $(1+\sqrt{C(h+\eta)\ln^4(2/\eta)})^{3k}$ by the same preorder count. Choosing $c'$ close enough to $d/(d-1)$, then $\eta$ and then $h$ small proves (3).

## Removing positions used by every subset

Write $`t_d=(d-1)/d`$. A tuple with equal sums gives a return by assigning the label $`\omega_i`$ to each position of its $i$-th subset. Conversely a return asserts equality since the only linear dependence among the simplex vectors is the common one. Removing all positions used by every subset leaves $d$ sets $`U_i`$ of a common size $j$, with empty total intersection. We call these a residual tuple when they are individually admissible and have equal sums. Pairwise intersections are allowed.

Every primitive piece of a residual tuple has at least $d+1$ terms. Indeed if a color is missing, each present color must have zero sum, which is excluded at these short sizes. If every color occurs and the length is $d$, all colors must use the same single position by nontorsion. This is excluded by the empty total intersection.

For each fixed $k$ the number of primitive classes in (3) is bounded for all units by a constant depending only on $d,k$. Choose complex numbers $`c_1,\ldots,c_{d-1}`$ linearly independent over $\mathbb Q(\beta)$ and put $`c_d=-\sum_{i<d}c_i`$. Replacing $`\omega_i`$ by $`c_i`$ preserves exactly the vanishing subsums. Apply the [rank-one count (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) to each label list after dividing by a distinguished summand. More precisely this gives the bound $`(C_d k)^{C_d k}`$.

Take $`u=\lambda t_d H`$ for fixed $`0<\lambda<1`$. By tightness take $E$ in (3) carrying at least $(1-\delta)H$ for $\delta$ small enough, so $`\lambda(1+\epsilon)/(1-\delta)<1`$. With each occupied color at a site costing $u$, the sum over primitive pieces of length greater than $d$, placed on the $n$ sites, is $`O_\lambda(nH^{d+1})`$. In fact up to $`k=C_1 L`$ use the rank-one bound, separating $k=d+1$ and finitely many subsequent lengths, and using $`(C_d k)^{C_d k}\le H^{-k/2}`$ for the rest. Above that use the geometric decay from (3), taking $`C_1`$ large. Each class has at most $n$ translates.

Decompose into primitive pieces. Each specific placed piece occurs at most once because every labeled position is used at most once. Bounding the sum over all subsets of pieces by the product of one plus their weights shows that the number $`R_j`$ of residual tuples satisfies

~~~math
                    R_j\le u^{-dj}e^{O_\lambda(nH^{d+1})}.           \tag{5}
~~~

For an admissible first subset $A$ let $`T_j(A)`$ count the ways to choose the other $d-1$ admissible subsets of its sum so that the common intersection has size $r-j$. Take $`T_j=0`$ for inadmissible $A$. Thus

~~~math
        \sum_{j=0}^r T_j(A)=B(A)^{d-1},\qquad
         \mathbb E T_j\le \frac{\binom n{r-j}}{N} R_j .
~~~

The inequality drops exclusions on the choice of the common sites. For $\alpha=j/r$, (5) and $`(r)_j/(n-r)^j`$ as a bound on the binomial ratio give

~~~math
   \frac1r\ln\mathbb E T_j\le
         \alpha\ln(Q/\lambda^d)-\alpha-(1-\alpha)\ln(1-\alpha)+o(1)   \tag{6}
~~~

uniformly in $j$, interpreting $0\ln0=0$. The expectation may vanish, with log $-\infty$.

## Changing the order by a multiple of the inverse logarithm

We need a finite description of the positions in a single color of the residual tuple. We use the [cost of partitioning a set into chains](the-size-of-a-fiber-seen-from-a-collision.md#describing-one-side-of-a-signed-return), with parameters specified here. Write $g$ for the largest log modulus among the expanding roots, so $g\asymp H$. Put $b=dL$ and choose $`s_0>0`$ so small that $`d s_0 b\le\frac12\ln(1/g)`$ eventually. A chain costs $b$ plus $a g$ times its span, for fixed sufficiently small $a>0$. Also allow any nonempty set of sites in one color from a translated primitive simplex piece of bounded length $`k\le k_0`$, at cost $b$. Use only patterns without repetitions in that color. There are boundedly many patterns up to translation by the count above. Write $D(U)$ for the minimum cost of partitioning $U$ in this way, with $D(\varnothing)=0$ in this section.

The estimates we need are

~~~math
 \begin{aligned}
       \sum_{|U|=j} e^{-D(U)}
             &\le (C/g)^j e^{O(ng e^{-b})},
    \\ \sum_{\rm residual\ tuples}
              \exp\left(s_0\sum_{i=1}^d D(U_i)\right)
             &\le (C/g)^{dj}e^{O(ng^{d+\nu})}
 \end{aligned} \tag{7}
~~~

for some $\nu>0$. The first is the chain sum in [estimate (7)](the-size-of-a-fiber-seen-from-a-collision.md#describing-one-side-of-a-signed-return), since the additional patterns still have boundedly many types.

For the second, at one root of log modulus $g$ use the replacement tree in the complexification of the simplex space with threshold $g$. The radial growth is exactly $e^s$ at height increment $s$. Each leaf adds a unit vector and the [two estimates (9)](the-size-of-a-fiber-seen-from-a-collision.md#a-tree-using-one-conjugate) use only the reverse triangle inequality for its norm. At each internal vertex place its immediate leaf children of each color into one chain for that color. At a vertex the start costs are at most $db$ and the span costs at most $da\sum s$. Therefore for a tree with $l$ internal vertices, weighting by $`e^{s_0\sum D}`$ costs at most

~~~math
                 g^{-l/2}\exp\left(s_0 da\sum s\right).
~~~

Choose $`2s_0da<1/8`$. The [tree estimate (10)](the-size-of-a-fiber-seen-from-a-collision.md#a-tree-using-one-conjugate) for $k$ terms with this span weight, or its square, is $C^k g^{-(k-1-l)}$ up to translation before the start costs. Labels at the leaves cost at most $d^k$.

For clarity, give each term weight $cg$ for $c$ sufficiently small. Including the starts, the bound per $k,l$ is $(Cc)^k g^{1+l/2}$. This suffices when $l>2d$ or $`k>C_1\ln(1/g)`$ with $`C_1`$ large. In the remaining range use Cauchy–Schwarz with the rank-one count, giving at most

~~~math
                      (Cc)^k(C_d k)^{C_d k/2}g^{(k+1)/2}.
~~~

The sum over $`k>k_0`$ is $O(g^{d+1})$ for large fixed $`k_0`$. For the bounded lengths $`d+1\le k\le k_0`$ the special patterns give cost $O(g^{d+1-1/2})$ including the starts. This proves the desired power per translate. Sum over $n$ translations, allow all subsets of pieces as for (5), and divide by $(cg)^{dj}$. This gives (7).

### The two directions of interpolation

For fixed $A,j$ let $`\mathcal T_j(A)`$ be the family counted by $`T_j(A)`$. Within each such tuple use the residual sets and write $`D_+=\sum_{i=2}^d D(U_i)`$. From the second line of (7), with the common sites restored as in (6),

~~~math
        \ln\mathbb E\sum_{\mathcal T_j(A)}
             \exp\left(s_0\sum_i D(U_i)\right)\le O(r) .              \tag{8}
~~~

Indeed $\ln(n/r)=dL+O(1)$ and $\ln(1/g)=L+O(1)$, so the terms of order $jL$ cancel.

Set $q=1+\theta/((d-1)L)$. If $`\theta<0`$ let $`D_j^*(A)`$ be the least $D(U)$ over all $j$-subsets of $A$. By the first line of (7) and inclusion probability at most $(r/n)^j$,

~~~math
          \ln\mathbb E e^{-D_j^*}\le -(d-1)jL+O(r).
~~~

Use $`v=(1-q)/s_0`$ and Hölder as in [the two-count interpolation (13)](the-size-of-a-fiber-seen-from-a-collision.md#interpolating-the-two-counts),

~~~math
     \mathbb E T_j^q\le
       (\mathbb E T_j)^{q-v}
       (\mathbb E T_j e^{s_0 D_j^*})^v
       (\mathbb E e^{-D_j^*})^{1-q}.
~~~

The middle expectation is bounded by (8) after exponentiation, since $`U_1`$ is one of the candidate sets in the minimum.

If $\theta>0$, for fixed $A$ the common sites can be specified in $\binom rj$ ways. Sum over the other colors in (7) independently. This gives

~~~math
             \sum_{\mathcal T_j(A)} e^{-D_+}
                            \le \exp((d-1)jL+O(r)).
~~~

Hölder on this family gives

~~~math
        T_j^q\le \left(\sum_{\mathcal T_j(A)} e^{-D_+}\right)^{q-1}
                           \sum_{\mathcal T_j(A)} e^{(q-1)D_+}.
~~~

Average the second sum and interpolate between $`\mathbb E T_j`$ and the bound in (8), with weight $`(q-1)/s_0`$ on (8).

In both cases the resulting bound on $`r^{-1}\ln\mathbb E T_j^q`$ is the right side of (6) plus $\alpha\theta+o(1)$. Indeed the finite upper estimate in (6) stays bounded, and the factors of order $1/L$ multiply only bounded errors after dividing by $r$. Sum over $j$, paying at most $(r+1)^{\max(q-1,0)}$ in addition to the sum of the moments, and send $\lambda$ up to one. Maximization in $\alpha$ proves the upper bound in (1).

## Lower bound and concentration

Make a graph on the positions by joining two sites which occur together in some primitive positive zero sum of size at most $d$. The degree is bounded in terms of $d$ by the fixed-length rank-one count. Independent sets are admissible.

Fix $`0<\alpha\le1`$, $j=\lfloor\alpha r\rfloor$, $`w=\lfloor j/(t_d H)\rfloor`$. Use $j$ sites in the first $w$ positions and $r-j$ outside. First choose an independent outside set and then an independent inside set avoiding its neighbors. The available counts on the two sides are at least

~~~math
                 \binom{n-w}{r-j}e^{-o(r)},\qquad
                 \binom wj e^{-o(r)}
~~~

respectively, uniformly in the outside choice. Indeed in a set of $m$ sites with $b$ forbidden one may choose $l$ independent sites in order with at least $m-b-C l$ choices at each step. After division by $l!$ this costs $O(l(b+l)/m)$ in the log when $b+l=o(m)$. Here $b=O(r)$ inside, $r/w=O(H)$ and $r/n=o(1)$.

There are at most $`\exp(wH+D\ln(20n))=\exp(j/t_d+o(r))`$ sums on the first interval by the [box estimate (3)](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). Thus as in [the two-interval lower bound (4)](the-size-of-a-fiber-seen-from-a-collision.md#a-lower-bound-from-two-intervals), with $p=d+\theta/L$,

~~~math
    \mathbb E B(A)^{p-1}\ge
        \frac{\binom{n-w}{r-j}}{N}
             \left(\binom wj\right)^{p}\exp\left(-(p-1)j/t_d-o(r)\right).         \tag{9}
~~~

Use $`\ln\binom wj=j(1+L-\ln t_d)+o(r)`$ and

~~~math
      \ln\frac{\binom{n-w}{r-j}}N
        =-j\ln(n/r)-r[\alpha+(1-\alpha)\ln(1-\alpha)]+o(r).
~~~

Since $`(d-1)/t_d=d`$, the log of (9) divided by $r$ is

~~~math
                     \alpha\ln(Qe^\theta)-\alpha
                          -(1-\alpha)\ln(1-\alpha)+o(1).
~~~

Using just independent subsets gives the endpoint $\alpha=0$. Maximization proves (1).

At $\theta=0$ the unique maximizer is $`(1-1/Q)_+`$. The probability of a given $j$ in the tuple law is $`\mathbb E T_j/\mathbb E B^{d-1}`$. Restrict (6) to the closed set outside any neighborhood of the maximizer, then take $\lambda$ close to one to get exponential concentration. For $\ln B/(rL)$, the limiting log moment generating function at speed $r$ under the same law is $\Psi(Qe^\theta)-\Psi(Q)$. Its derivative at zero is $`(1-1/Q)_+`$, including at $Q=1$. Exponential Markov bounds on both sides give (2).

## The ranks between the two endpoints

Let $`b_i`$ be the sizes of the nonempty admissible classes in decreasing order. Write

~~~math
           J(t)=t\ln Q-t-(1-t)\ln(1-t) .
~~~

If $\ln(N/i)/(d rL)\to t\in(0,1)$ then

~~~math
       \boxed{\displaystyle
            \ln b_i=\frac1d\ln(N/i)+\frac rd J(t)+o(r).}             \tag{10}
~~~

In particular the indicated ranks exist eventually.

For $y/(rL)\to t$ put $F(y)=\Pr(\ln B(A)\ge y)$, treating zero sizes as having log $-\infty$. Then

~~~math
                 \ln F(y)=-(d-1)y+r J(t)+o(r).                       \tag{11}
~~~

The upper bound follows from (1) using $\theta=-\ln(Q(1-t))$. For the lower bound, with $j/r\to t$ use the choices from (9). At least half of the allowed inside sets at each fixed outside choice have log class size at least

~~~math
              j(1+L-\ln t_d-1/t_d)-o(r)
~~~

by counting all smaller classes against the number of possible sums. Take a common upper bound for the error magnitude over a compact subinterval about $t$, add it to $y$, divide by $`1+L-\ln t_d-1/t_d`$ and round upward to get $j$. The log class size guaranteed this way is $y+o(r)$ or higher, with the chosen lower threshold at least $y$, because $L=o(r)$. The log probability of these choices plus $(d-1)y$ is bounded below by the log of the right side of (9) at $p=d$, up to $o(r)$. This proves (11).

The number of classes above the threshold is between $N[F(y)-F(y+\epsilon r)]e^{-y-\epsilon r}$ and $N F(y)e^{-y}$ for every fixed $\epsilon>0$. By (11) the ratio of the two probabilities in the difference goes to zero. Send $\epsilon$ to zero, then bracket the rank by shifting the right side of (10) by $\pm\epsilon r$. This proves (10).

For example, at $K=1$ and rank $\lceil\sqrt N\rceil$ this gives

~~~math
       \ln b_{\lceil\sqrt N\rceil}
           =\frac{\ln N}{2d}
                +\frac r{2d}\left(d\ln\frac d{d-1}-1+\ln2\right)
                +o(r).
~~~

## The very largest classes

The result at ranks $\ln i=o(rL)$ requires a different argument to see the log size to within $o(r)$. For every fixed integer $m>d$ one has

~~~math
       \boxed{\displaystyle
          \ln\sum_i b_i^m
            =m rL +m r\ln\frac m{m-1}+o(r).}                         \tag{12}
~~~

Keep the original admissibility cutoff $d$ in all these formulas. To prove the upper bound apply (3) with $m$ labels. In an admissible tuple every primitive piece has length at least $d+1$, including pieces using all labels. By the same summation as in (5), all tuples cost at most $\exp(O(nH^{d+1}))$ at activity $\lambda (m-1)H/m$ per labeled occurrence. Each tuple being counted has $mr$ occurrences. Divide by the power of the activity and let $\lambda$ increase to one. For the lower bound use $w=\lfloor mr/((m-1)H)\rfloor$ and place all $r$ sites there, just as in (9) with $\alpha=1$ and the indicated new width. This proves (12).

If $\limsup(\ln i)/r\le1$ then

~~~math
                         \boxed{\ln b_i=rL+o(r).}                    \tag{13}
~~~

For the upper bound use $`b_1^m\le\sum b_i^m`$ and let the fixed integer $m$ increase after taking the limit in $H$. For the lower bound fix $c>1$, take $w=\lfloor cr/H\rfloor$, and count independent $r$-sets in this interval. There are $\exp(r[L+1+\ln c]+o(r))$ of them with at most $\exp(cr+o(r))$ sums. Half of these sets belong to classes of log size at least $r[L+1+\ln c-c]+o(r)$. The upper bound on $`b_1`$ shows that there must be at least $\exp((1+\ln c)r+o(r))$ such classes. Now let $c$ decrease to one.

### Ranks exponential in the subset size

There is an exact second term at further ranks. Write $`c_m=m/(m-1)`$ for integers $m\ge d$. If $(\ln i)/r\to c$ is finite, then

~~~math
    \boxed{\displaystyle
       \frac{\ln b_i}r-L\longrightarrow
       \begin{cases}
            \ln c_d-c/d & c\ge c_d,
            \\ 1+\ln c-c & c=c_m,\quad m>d .
       \end{cases}}                                                    \tag{13a}
~~~

The two expressions agree at $`c=c_d`$. Here are the bounds that give both lines. For any $m\ge d$, set $p=m$ for $m>d$, and $p=d+\theta/L$ for $m=d$, with fixed $\theta$ sufficiently large that $Qe^\theta>1$. Then

~~~math
     \frac1r\ln\sum_i b_i^p \le pL+m\ln c_m+\xi_m+o(1),\qquad
       \xi_d=\frac{e^{-\theta}}Q,\quad \xi_m=0\quad(m>d).
~~~

This is (12) or, at $m=d$, (1) with $\ln N/r=dL+1-\ln K+o(1)$. Apply $`i b_i^p\le\sum b_j^p`$ and then let $\theta$ increase to obtain the upper bounds.

For the lower bounds fix $u>0$, $a\ge0$. Take $k=\lfloor ar/(dL)\rfloor$ outside sites and $r-k$ inside the first $\lfloor u(r-k)/H\rfloor$ sites, using the same independent sets as in (9). The outside choices have log count $ar+o(r)$ by Stirling. At each outside choice there are at least

~~~math
       \exp\left(r[L+1+\ln u-a/d]+o(r)\right)
~~~

inside choices, with at most $\exp(ur+o(r))$ different sums. Keeping the larger classes at each outside choice leaves at least half these sets, each with log class size at least $r[L+1+\ln u-a/d-u]-o(r)$. All the retained sets are distinct, even if some outside choices lead to the same sum.

Let $R$ count their distinct sums. Their total number is at most $`R^{1-1/p}(\sum b_i^p)^{1/p}`$. Hence

~~~math
      \liminf\frac{\ln R}r\ge
         c_m\left(1+\ln(u/c_m)+a(1-1/d)\right)
~~~

after sending $\theta$ to infinity. For $`c\ge c_d`$ take $m=d$, $`u=c_d`$, $`a=c-c_d+\delta`$ with $\delta>0$. The bound is $c+\delta$, so the size threshold applies at rank $i$. Let $\delta$ tend to zero. For $`c=c_m`$ with $m>d$ use $a=0$ and $`u=c_m+\delta`$ and do the same. This proves (13a). The estimates leave gaps between the isolated values $`c_m`$ in $`(1,c_d)`$.

## When short positive sums occur

The preceding estimates are for the full counts whenever no positive sum of length at most $d$ vanishes. If there is such a sum, its **least** length $a$ can be taken constant along a subsequence. Assume a translate of a shortest pattern fits inside $[0,n)$, and let $T$ denote the number of translates that fit. Here is a precise modification in a regime where a short relation can dominate. Suppose $`a<d`$ and $T\gg n$. Let $`\widetilde b_i`$ be all the class sizes without any exclusions. Then

~~~math
                     \ln\widetilde b_1
                           =\frac{d}{a}rL+O(r).                      \tag{14}
~~~

Indeed there are $`\gg_a n`$ pairwise disjoint translates by greedy selection, since each translate meets at most $a^2$ translates. Reserve $r\bmod a$ sites by dropping any translates meeting them, and adjoin a choice of $\lfloor r/a\rfloor$ disjoint patterns to those sites. This gives the lower bound at one target by the binomial coefficient, using $L=o(r)$.

For the upper bound peel off disjoint primitive positive sums of size at most $d$ until none remain. There are at most $`C_d n`$ possible pieces by the rank-one count. When $j$ sites remain the number of collections of removed pieces is at most

~~~math
        \sum_{l\le(r-j)/a}\binom{\lceil C_d n\rceil}l
                     \le\exp((r-j)d L/a+O_d(r)),
~~~

using $\ln(n/r)=dL+O(1)$ and $l\ln(r/l)=O(r)$. For each specified remaining sum and $j\le r$, the number of admissible remainders is at most $`\exp(jL+O_d(r))`$. Indeed take $m=d+1$ and repeat the weighted upper bound for (12) for $m$ such remainders at any fixed $`\lambda<1`$. This yields the upper bound in (14) by summing over $j$. The same upper bound holds with $a=d$ or without a positive lower bound on $T/n$.

The exact transition at integer orders and the estimates for the highest ranks are consequences of small log measure under the tightness assumption. A uniform improvement over a forced rank, or a separate exclusion of small measures with diffuse expanding log masses, still requires an argument.
