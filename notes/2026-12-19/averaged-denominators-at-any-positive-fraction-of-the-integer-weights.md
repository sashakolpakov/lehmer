# Averaged denominators at any positive fraction of the integer weights

The [finite interval test](one-integer-weight-for-every-relation-at-a-prescribed-power.md#a-finite-interval-test) can use **any** list of $\lceil\eta D\rceil$ distinct integer weights for any fixed $\eta>0$. The list may depend on the input. The polynomial in the initial test need not be reciprocal. We keep the prescribed first prime stride above $D^2$.

For each fraction $1/(y^q-a)$ we measure the larger of its integer denominator and the largest absolute conjugate of the cleared numerator. At finite places we count how many roots and weights have the same residue at each precision. At infinity the same counting inequality pays for clusters of conjugates very close to a tested integer. This allows us to retain every weight in the interval test. For the integer denominators alone we give a bound with at most $2d$ exceptional strides in a dyadic interval.

## Product bound with an integer parameter

Let $y$ be a nontorsion algebraic unit of degree $d\le D$, with conjugates $y_i$, and let $H=\ln M(y)$. Take any positive integer $q$ for which $z=y^q$ has degree $d$. Write $z_i=y_i^q$ and

~~~math
              L=\sum_{i\lt j}\max(\ln|y_i|,\ln|y_j|)\le (d-1)H .
~~~

The upper bound follows by replacing each maximum by the sum of the two positive parts. Let $\mathcal A$ be a set of $m\ge1$ different integers in $[2,A]$. For each $a\in\mathcal A$ define

~~~math
 \begin{aligned}
    n_a&=\min\{n\in\mathbb Z_{>0}:n/(z-a)
                      \text{ is an algebraic integer}\},
    \\ R_a&=\ln\max\left(n_a,\max_i\frac{n_a}{|z_i-a|}\right).
 \end{aligned}
~~~

We use the full ring of integers. Such $n$ exist since $z-a$ is a nonzero algebraic integer. They form the positive part of an ideal of $\mathbb Z$, so every such $n$ is a multiple of $n_a$.

**Theorem.** For every integer $k\ge1$, put $C_k=k(k+1)/2$. Then

~~~math
 \boxed{\displaystyle
 \begin{aligned}
 C_k\sum_{a\in\mathcal A} R_a
     &\ge kmqH-qL-kd\sum_{a\in\mathcal A}\ln(2(a+1))
     \\ &\qquad{}-\binom d2\ln2
             -k^2\sum_{\substack{a,b\in\mathcal A\\a\lt b}}\ln|a-b| .
 \end{aligned}}                                                     \tag{1}
~~~

In particular, for $D\ge2$ and $A=D^{10}+1$,

~~~math
          \frac1m\sum_a R_a
                \ge \frac{m}{2D+2m}qH-O(m\ln D).                    \tag{2}
~~~

All implied constants below are absolute unless indicated. For a list much longer than $D$, taking $k=1$ in (1) gives the larger main term $(1-(d-1)/m)qH$ with error $O(m\ln D)$. Any average bound for a shorter list also holds for a longer one by averaging over all sublists of the chosen length.

## Counting congruences between roots and weights

For a rational prime $p$ work in an algebraic closure of $\mathbb Q_p$ with valuation $v(p)=1$, using all $d$ roots of the minimal polynomial of $z$. Write $\delta_{ia}=v(z_i-a)$ and $\nu_a=v(n_a)$. Integrality gives $0\le\delta_{ia}\le\nu_a$. We claim that

~~~math
   k\sum_{i,a}\delta_{ia}
     \le C_k\sum_a\nu_a+\sum_{i\lt j}v(z_i-z_j)
                       +k^2\sum_{a\lt b}v(a-b).                         \tag{3}
~~~

At real depth $u>0$ take all roots and the weights with $\nu_a\ge u$. Group them into classes by $v(x-x')\ge u$. In a class containing $r$ roots and $s$ weights we have

~~~math
          \binom r2+C_k s+k^2\binom s2-krs
                    =\frac{(r-ks)(r-ks-1)}2\ge0 .                   \tag{4}
~~~

This uses the integrality of $r-ks$. Every root-weight pair of valuation at least $u$ is counted since its weight has $\nu_a\ge u$. Summing over classes and integrating over $u$ gives (3), bounding the weight-weight count by allowing all weights.

Multiply (3) by $\ln p$ and sum over primes. Write $N$ for the field norm to $\mathbb Q$. The sum of the root-pair terms is the logarithm of the absolute Vandermonde product at infinity, since its square up to sign is the nonzero integer discriminant of the power basis of $z$. The root-weight terms give the integer norms. Thus

~~~math
      k\sum_a\ln|N(z-a)|
          \le C_k\sum_a\ln n_a+\sum_{i\lt j}\ln|z_i-z_j|
                          +k^2\sum_{a\lt b}\ln|a-b| .                    \tag{5}
~~~

Here and below $z_i$ again denote the complex conjugates.

## Counting the archimedean losses

Put $e_{ia}=\ln^+(1/(2|z_i-a|))$ and $E_a=\max_i e_{ia}$, where $\ln^+x=\max(0,\ln x)$. Then

~~~math
           \ln|N(z-a)|\ge qH-d\ln(2(a+1))-\sum_i e_{ia}.              \tag{6}
~~~

Indeed when $|z_i|\le a+1$, use $|z_i-a|\ge e^{-e_{ia}}/2$. Otherwise use $|z_i-a|\ge |z_i|/(a+1)$.

The open disks of radius $1/2$ around the integers $a$ are disjoint. If two roots lie in the same such disk, then both have modulus greater than one and their mutual distance is at most $\exp(-\min(e_{ia},e_{ja}))$. For every other pair use $|z_i-z_j|\le 2\max(|z_i|,|z_j|)$. Hence

~~~math
       \sum_{i\lt j}\ln|z_i-z_j|
          \le qL+\binom d2\ln 2-\sum_a\sum_{i\lt j}\min(e_{ia},e_{ja}).
                                                                        \tag{7}
~~~

For each $a$, take $`r=\#\{i:e_{ia}\ge u\}`$ in (4) with $s=1$, and integrate over $0<u\le E_a$. We obtain

~~~math
               k\sum_i e_{ia}\le C_k E_a+
                                  \sum_{i\lt j}\min(e_{ia},e_{ja}).      \tag{8}
~~~

Substitute (6) and (7) in (5). Equation (8) bounds the remaining cost by $C_k\sum_a E_a$. Since $\ln n_a+E_a\le R_a$, this proves (1).

For (2) take $k=\lceil2D/m\rceil$. Then $km\ge2D$ and

~~~math
     \frac{kmqH-qL}{m C_k}\ge\frac{qH}{k+1}
                            \ge\frac{m}{2D+2m}qH .
~~~

After division by $mC_k$ the three error terms in (1) total at most

~~~math
   \frac{2d}{k+1}\ln(2(A+1))
       +\frac{d(d-1)}{mk(k+1)}\ln2
       +\frac{k}{k+1}(m-1)\ln A
   \ \le\ m\left(\ln(2(A+1))+\tfrac14\ln2+\ln A\right).
~~~

## Any positive fraction of the weights in one prime cycle

Use $A=D^{10}+1$ and the [interval test](one-integer-weight-for-every-relation-at-a-prescribed-power.md#a-finite-interval-test). Thus $q$ is the first prime above $D^2$, $p$ has $8Dq$ bits, and $x\in\mathbb F_p^\times$ has order at least $8Dq$ and satisfies a monic integer equation of degree at most $D$ with constant coefficient $\pm1$ and coefficient magnitudes at most $2^{D+1}$. At a weight $a$ a hit at depth $j$ means

~~~math
                 w+(x^q-a)V(x)=0\pmod p,\qquad
            0<|w|<2^j,\qquad V\in\mathbb Z[T],\qquad
                  \deg V\lt D,\quad\|V\|_\infty<2^j .
~~~

Let $m_a$ be the first depth, recording $q$ if no hit occurs through depth $q$. We can give each input any list $\mathcal A$ as above. For the factor $y$ selected in the [lifting proof](one-integer-weight-for-every-relation-at-a-prescribed-power.md#proof-of-the-finite-interval-test) we have

~~~math
       \boxed{\displaystyle
          \max_{a\in\mathcal A}\frac{m_a\ln2}{q}
             \ge \min\left(\ln2,\frac{m}{2D+2m}H\right)
                       -O\left(\frac{m\ln D}{q}\right).}             \tag{9}
~~~

Indeed the lifting proof gives a nontorsion unit $y$ of degree $d\le D$ with $y^q$ still of degree $d$, such that every hit through depth $q$ satisfies

~~~math
                          w+(z-a)V(y)=0 .
~~~

Thus $n_a$ divides $w$. At any conjugate with $|z_i-a|\ge1/2$ we have $n_a/|z_i-a|\le2|w|$. At closer conjugates use

~~~math
      \frac{n_a}{|z_i-a|}\le|V(y_i)|
          \le 2^j D(A+1)^{(D-1)/q}
~~~

since $|y_i|^q\le A+1$. Consequently every hit has $R_a\le j\ln 2+O(\ln D)$. If any depth is recorded as $q$ the left side of (9) is $\ln2$. Otherwise (2) proves (9).

Fix any $\eta>0$ and take $m=\lceil\eta D\rceil$. Uniform exponential growth is equivalent to the existence of $0<c<1$ such that, for every sufficiently large $D$, every eligible input and every supplied list, some listed weight has no hit at depth $\lfloor cq\rfloor$. In fact if the log measures have a positive infimum, (9) gives this conclusion for any sufficiently small $c$ depending on $\eta$ and the infimum. Conversely if that infimum is zero, the [simultaneous upper construction](one-integer-weight-for-every-relation-at-a-prescribed-power.md#proof-of-the-finite-interval-test) gives a single eligible input with a hit for every weight in the entire range at that depth for all large $D$. We use the [equivalence with ordinary binary growth](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle).

## Integer denominators alone

Keep $y$ and the list fixed and let $q$ vary over the integers $D^2<q\le2D^2$. Assume $D$ sufficiently large and $A=D^{10}+1$. Except for at most $2d$ strides, every stride in this range retaining degree $d$ satisfies

~~~math
 \begin{aligned}
       \max_a\ln n_a &\ge\frac{m}{4D+2m}qH-O(m\ln D),
       \\ \frac1m\sum_a\ln n_a &\ge\frac{m}{8D+4m}qH-O(m\ln D).
 \end{aligned}                                                       \tag{10}
~~~

For any fixed pair $i,a$, at most one stride in the interval has $|y_i^q-a|<D^{-4}$. Indeed such a stride forces $\ln|y_i|\ge\ln(2-D^{-4})/(2D^2)$, whereas the allowed interval for $q\ln|y_i|$ has length $\ln((a+D^{-4})/(a-D^{-4}))=O(D^{-4})$. The number of incidences over all strides is at most $dm$. Hence at most $2d$ strides can have more than $m/2$ weights affected. At every other stride retaining the degree, at least $m/2$ weights satisfy $R_a\le\ln n_a+4\ln D$. Apply (2) to this sublist to obtain the first estimate and, using $\ln n_a\ge0$ on the omitted weights, the second.

In particular this works for any fixed list of small primes in the range of weights. It also works at **every** degree-preserving stride in the interval if $y$ has at most $m/2$ conjugates of modulus above one. Only these conjugates can come within $D^{-4}$ of a weight, and each can affect at most one weight at a given stride. Thus two weights suffice for (10) at a Salem number.

The bounds scale with $H$. An absolute lower bound for the maximum normalized hit depth, which would imply a uniform gap in $H$, remains open.
