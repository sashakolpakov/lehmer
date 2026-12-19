# Products of two ordinary binary sums at every prime

When the log binary count per site tends to zero, the product set has twice the original log count up to a vanishing relative error. This holds after arbitrary translations, uniformly over all primes. Counting multiplicative cubes gives a power of growth inside every subset of size at least a fixed power of the original count.

## A positive exponential bound

Let $p$ be any odd prime, $1\le m\le\lceil\log_2p\rceil$ and $y$ of multiplicative order at least $m$. Set

~~~math
 B=\left\{\sum_{i=0}^{m-1}\epsilon_i y^i:
                                  \epsilon_i\in\{0,1\}\right\},
 \qquad M=|B|,\quad S=\ln M,\quad Q=2S-\ln|B+y^m\cdot B|.
~~~

Use $a\cdot B$ for scalar multiplication and $AB$ for the set of products. In particular $0\le Q\le S$.

**Theorem 1.** Fix $0<\delta\le1$, $r=\lceil4/\delta\rceil$ and $\epsilon_\delta=2^{-r-2}$. If **any** translate of $B$ contains a set $A$ of nonzero elements with

~~~math
          |A|\ge M^\delta,\qquad
          \min\{|AA|,|A/A|\}\le |A|^{1+\epsilon_\delta},
~~~

then $M\ge\exp(c_\delta m)$ for some $c_\delta>0$. There is no exceptional set of primes or hypothesis on a shorter word.

Moreover, for any fixed $\epsilon>0$, if two translates satisfy

~~~math
             |(B-u)(B-v)|\le M^{2-\epsilon},
~~~

then $M\ge\exp(c_\epsilon m)$ for a positive constant depending only on $\epsilon$. This applies also to quotients with zero removed.

### The quantitative estimates

Write

~~~math
      \rho=S/m,\qquad T=\ln(1/\rho),\qquad E=\frac{\ln(2+T)}{1+T}.
~~~

Suppose $\rho$ is sufficiently small. Let $f$ be the degree from the [common height estimate](common-losses-at-several-native-dilates.md#the-same-inequality-at-one-prime), so $1\le f\ll Q/T$.

For $A\subseteq\mathbb F_p^\times$ let $\mathcal C_r(A)$ count ordered tuples $(v,a_1,\ldots,a_r)$ of nonzero residues with

~~~math
                    v\prod_{i\in I}a_i\in A
                         \qquad(I\subseteq\{1,\ldots,r\}).
~~~

Include repeated vertices. Thus $\mathcal C_1(A)=|A|^2$ and $\mathcal C_2(A)$ is the multiplicative energy, the number of quadruples $b c=b'c'$ in $A$. More generally require each vertex to lie in its own prescribed translate of $B$.

**Theorem 2.** For $r\ge2$ with $rf\le c\ln p$ for sufficiently small absolute $c$, the count in this more general experiment satisfies

~~~math
             \boxed{\displaystyle
      \ln\max(1,\mathcal C_r)
            \le 2S+O\left(EQ+r f+r\ln(2+S/r)\right).}               \tag{1}
~~~

For a single translate with zero removed the main term is attained within $O(1)$ from below, by taking all directions except one equal to one. For fixed dimension the upper bound is $2S+o(S)$ as $\rho\to0$, since $M\ge m+1$ by the distinct powers and zero.

In particular for arbitrary $u,v$,

~~~math
 \boxed{\displaystyle
        0\le 2S-\ln|(B-u)(B-v)|
                      \ll E Q+\ln(2+S) .}                            \tag{2}
~~~

Indeed assign two opposite vertices of a square to the two specified translates and the other two to the same translates. Counting nonzero product collisions and applying Cauchy–Schwarz gives (2), since there are at least $(M-1)^2$ nonzero input pairs. For quotients interchange the relevant vertices. Both proofs work at a nontorsion algebraic unit, with translations in its field and no prime restriction on $r$.

## How many slopes have a given height

For a number field $K$ of degree $d$ and $b\in K^\times$ put $`H_*(b)=d h_{\rm W}(b)`$ for absolute logarithmic Weil height $h_{\rm W}$. Uniformly in the field,

~~~math
                 \#\{b:H_*(b)\le h\}\le \exp(2h+O(d))
                                  \qquad(h\ge0).                    \tag{3}
~~~

At infinity split the points into at most $2^d$ choices of charts according to whether $|\sigma b|$ exceeds one. In a chart record $\sigma b$ or its inverse, whichever has modulus at most one. Use one coordinate for each conjugate pair. For distinct $b,b'$ in the same charts the product of the absolute coordinate differences, counting complex pairs twice, is at least $e^{-2h}$. Indeed the factor for an embedding is

~~~math
     \frac{|\sigma(b-b')|}
          {\max(1,|\sigma b|)\max(1,|\sigma b'|)} .
~~~

At finite places the analogous factor is at most one. The product formula proves the claim. Thus the points are separated in maximum norm by $e^{-2h/d}$. Packing in the product of intervals and disks of radius one in real dimension $d$ gives (3).

For $l\ge1$ it follows that

~~~math
 \#\left\{(b_1,\ldots,b_l):\sum_i H_*(b_i)\le h\right\}
        \le \exp\!\left(2h+O(ld+l\ln(2+h/l))\right).                 \tag{4}
~~~

Round each height down and apply (3) with the upper endpoint of each interval. There are at most $\binom{\lfloor h\rfloor+l}{l}$ rounded profiles.

### The direction estimate for a square

Let $U(a)=\max_z|B\cap(z+a\cdot B)|$. By the [single intersection theorem (2)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#the-height-bound) all slopes with $\ln U(a)>C Q/T$ have distinct lifts in one field of degree $d\ll Q/T$, with height at most $S-\ln U(a)+O(EQ)$. Thus (3) gives

~~~math
      \#\{a\ne0: U(a)\ge t\}
                      \le (M/t)^2\exp(O(EQ))\qquad(2\le t\le M).     \tag{5}
~~~

For the lower range $\ln t\le C Q/T$, use the ratio of two nonzero differences supplied by any two intersection points. There are at most $|B-B|^2$ such ratios. Indeed $\ln|B-B|\le S+O(EQ)$ by the [tripling estimate](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) at the chosen native model and [comparison (8)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model). Here $-B$ is a translate of $B$ by complementing the bits, and reduction only decreases cardinality.

Even allowing a different maximizing translate for every slope, grouping sizes in dyadic intervals now gives

~~~math
        \sum_{a\ne0,\ U(a)\ge2} U(a)^2
                          \le (1+S)\exp(2S+O(EQ)).
~~~

## The recursion for cubes

For an ordered list of $l$ directions $\mathbf a$, let $N(\mathbf a)$ count starting values giving the required translated memberships at its $2^l$ vertices. Shifting the base vertex back to $B$ makes every other condition an affine map into $B$ with slope $\prod_{i\in I}a_i$. By the [simultaneous height theorem (4)](common-losses-at-several-native-dilates.md#the-same-inequality-at-one-prime), under $(l+1)f\le c\ln p$, for $\ln N(\mathbf a)>C f$ the individual lifts $b_i$ of $a_i$ in one common field satisfy

~~~math
         \sum_{i=1}^l H_*(b_i)
                 \le S-\ln N(\mathbf a)+O(EQ+lf).                    \tag{6}
~~~

Indeed all partial products have qualifying intersections, so their lifts are the corresponding products. At each place the maximum over the subset products uses just the factors with positive local logarithm. The leading height cost in (6) is paid **once**, independently of $l$.

For any $t>Cf$ apply (4) to (6). This gives

~~~math
       \#\{\mathbf a:\ln N(\mathbf a)\ge t\}
        \le \exp\!\left(2S-2t+
                 O(EQ+lf+l\ln(2+S/l))\right).                        \tag{7}
~~~

Here $d\le f$, $EQ\ll S$ and $l\ln(2+S/l+f)\ll l\ln(2+S/l)+lf$. An empty range is automatic.

To pass to $l+1$ directions split on the last direction. For each $\mathbf a$ let $N_0,N_1$ be the counts from its two opposing faces. The two nonzero starting values determine the new direction uniquely, so the full count is $\sum_{\mathbf a}N_0 N_1$. Write $F_l$ for the largest count over all prescribed vertex translations in dimension $l$. In particular $F_1\le M^2$.

The part where either face count is at most $e^{Cf}$ contributes at most $2 e^{Cf} F_l$. For the rest use $2N_0N_1\le N_0^2+N_1^2$ and group each log size into intervals of length one starting just above $Cf$. Equation (7) gives

~~~math
    F_{l+1}\le 2e^{Cf}F_l+
          \exp\!\left(2S+O(EQ+lf+l\ln(2+S/l))\right).
~~~

For the first interval use (7) by taking a right limit. The factor $1+S$ for the number of intervals is absorbed since $\ln(1+S)\ll l\ln(2+S/l)$. Iteration proves (1), using monotonicity of $l\ln(2+S/l)$. The additive term $O(EQ)$ in the exponent does not accrue a factor $r$.

## Forcing growth in every large subset

For any nonempty $A\subseteq\mathbb F_p^\times$ write $K_A=|A/A|/|A|$. Then

~~~math
           \mathcal C_r(A)\ge
                   \frac{|A|^{r+1}}{K_A^{2^r-r-1}}\qquad(r\ge1).      \tag{8}
~~~

Indeed all contributing $l$-tuples lie in $(A/A)^l$. For identical vertex sets Cauchy–Schwarz in the recursion gives $\mathcal C_{l+1}\ge\mathcal C_l^2/|A/A|^l$. Start at $\mathcal C_1=|A|^2$. Moreover $|A/A|\le |AA|^2/|A|$. Choose one representative $a/b$ for each quotient. The pair $(ac,bc)$ determines both this quotient and $c\in A$.

Take $r=\lceil4/\delta\rceil$ in (8) and suppose the first condition of Theorem 1 holds. Then $K_A\le|A|^{2\epsilon_\delta}$, so $\ln\mathcal C_r(A)\ge(r+1-1/2)\ln|A|\ge4S$. For sufficiently small $\rho$ depending on $\delta$, the size constraint on $r$ holds and (1) gives at most $3S$. This contradiction proves Theorem 1, with the final two-translate assertions following from (2).
