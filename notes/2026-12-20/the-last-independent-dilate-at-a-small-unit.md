# The last independent dilate at a small unit

At an odd prime $p$ take $n=\lceil\log_2p\rceil$ and $x$ of order at least $n$. Write

~~~math
       S(x)=\left\{\sum_{i=0}^{n-1} b_i x^i:b_i\in\{0,1\}\right\},
       \qquad S_k(x)=\left\{\sum_{i=0}^{n-1} b_i x^i:
                       b_i\in\{0,1\},\ \sum_i b_i=k\right\}.
~~~

In the [ordered dilate test](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#three-integer-counts), $t$ slots are independent at $y$ if $(s_0,\ldots,s_{t-1})\mapsto\sum_{j<t}y^j s_j$ is injective on $S(x)^t$. Independence concerns distinct values, so separate bit representations of one value are identified.

## The exact threshold for a single success

Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. For **every integer $t\ge68$**,

~~~math
 \boxed{\begin{gathered}
       \text{There is one eligible }(p,x,y)
                     \text{ with }t\text{ independent slots}
           \quad\Longleftrightarrow\quad th<\ln2 .
 \end{gathered}}                                                       \tag{1}
~~~

When this holds, for every sufficiently large bit length there is a pair $(p,x)$ at which all but a proportion $O(p^{-c_t})$ of nonzero $y$ work, for some $c_t>0$.

Indeed independence gives $|S(x)|^t\le p<2^n$. The [one in sixty-eight theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) supplies a unit with log measure $H$ and degree $d$ satisfying

~~~math
                    nH+0.38d\le\ln|S(x)|\lt n(\ln2)/t.                   \tag{2}
~~~

Conversely fix a nontorsion unit $\alpha$ with $tH<\ln2$. At every sufficiently large bit length take a prime and a reduction $x$ of $\alpha$ of [large order](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial), greater than $2n^2$. For this $x$ the [norm packing estimate (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) gives

~~~math
                     \ln|S(x)-S(x)|\le nH+d\ln(3n).
~~~

Any failure of independence makes $y$ a root of a nonzero polynomial of degree below $t$ with these difference coefficients. At most $(t-1)\exp(tnH+td\ln(3n))$ values fail. This proves (1) with its strict inequality and the claimed abundance.

## A jump of one slot with prescribed cardinalities

For each integer $D\ge204$, consider the following property of an input $(p,x)$. Set

~~~math
              R=\lfloor n^{1/(10(D+2))}\rfloor,\qquad
                         U=\lfloor D/204\rfloor.
~~~

For at least a proportion $1-n^{-1/10}$ of the nonzero scalars $y$, require **all** the following tests at once. Choose any nonempty $`J\subseteq\{0,\ldots,R\}`$ and integers $1\le a_j\le U$ for $j\in J$. Use the map

~~~math
                  (s_j)_{j\in J}\longmapsto \sum_{j\in J}y^j s_j ,
                    \qquad w=\sum_{j\in J}a_j .
~~~

- If $w\le D$, require injectivity on $\prod_{j\in J} S(x^{a_j})$.
- If $w>D$, require surjectivity onto $\mathbb F_p$ even on $\prod_{j\in J}S_{k_j}(x^{a_j})$ for **every** choice of integers $|k_j-n/2|\le n/(1000D)$. Require at least $p^{1/(5D)}$ distinct tuples for every target in each such test.

Call this property $\mathcal P_D$. In particular, taking all $a_j=1$, every $D$ of the directions are independent and every $D+1$ cover the field with the central cardinalities imposed separately. The same $x,y$ work when the directions, powers and cardinalities are chosen after seeing them.

**Theorem.** If one eligible pair at any prime satisfies

~~~math
                    |S(x)|^{3(D+1)^2}\le p ,                          \tag{3}
~~~

then at **every sufficiently large bit length** there is an eligible pair satisfying $\mathcal P_D$. Consequently if even one fixed $D\ge204$ admits no such pair at infinitely many bit lengths, we get the all-prime bound

~~~math
                     \boxed{|S(x)|> p^{1/(3(D+1)^2)}.}                \tag{4}
~~~

Thus to prove growth it would suffice to exclude one prescribed jump. Conversely if growth holds with exponent $c>0$, every $D>1/c$ is excluded at all sufficiently large lengths, by the test with $D$ unit weights. No exclusion for a fixed $D\ge204$ is proved here.

## Choosing a power in a narrow interval

Condition (3) supplies a nontorsion unit with log measure $H_0<(\ln2)/(3(D+1)^2)$ by the same argument as (2). We can arrange that no two distinct conjugates have quotient a root of unity without changing its measure. Indeed partition the conjugates by this equivalence relation. The classes have the same size, and their products are distinct even modulo roots of unity, since a class product equals a power of a representative times a root of unity. These products form one full orbit and preserve the sum of positive log moduli.

Every positive power of the new unit therefore preserves its degree and multiplies its log measure by that exponent. The interval

~~~math
                 \frac{\ln2}{D+2/3}< H <\frac{\ln2}{D+1/3}             \tag{5}
~~~

has length greater than $H_0$. Choose a positive power $\beta$ having log measure $H$ in (5). Write $d$ for its degree. Fix this unit for the remainder of the proof and take any sufficiently large bit length with a reduction $x$ of order greater than $2n^2$ as in (1). All constants in the required starting bit length may depend on $\beta,D$.

For $a\le U$, reduction preserves equality and distinctness of the binary readings at $\beta^a$. Indeed any nonzero difference has nonzero integral norm of absolute value at most

~~~math
                     n^d e^{(n-1)aH}\lt p ,
~~~

so its reduction cannot be zero. For the injectivity test it suffices to use the upper bound $\ln|S(x^a)-S(x^a)|\le naH+d\ln(3n)$. Thus for each choice with $w\le D$ there are at most

~~~math
                      R\exp(nDH+Dd\ln(3n))
~~~

bad $y$. There are $O_D((R+1)^D)$ choices, so the total exceptional proportion is exponentially small in $n$ by (5).

## Three disjoint arithmetic progressions

In the covering test one can stop on first reaching weight above $D$ and choose any one allowed reading for each extra slot. This costs no representations since the target for the chosen slots can be translated. Thus it is enough to treat lists with $|J|\le D+1$.

Set

~~~math
    m=\left\lfloor\frac n3\left(1-\frac1{100D}\right)\right\rfloor,
         \qquad l=\lfloor n/(1000D)\rfloor,\qquad b=\lfloor m/2\rfloor .
~~~

For each $1\le a\le U$ take the central set of readings $E_a$ on the first $m$ powers of $x^{3a}$ using exactly $b$ ones. The [fixed-cardinality theorem (9)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#fixing-the-number-of-chosen-sites) gives

~~~math
                         \ln|E_a|\ge 3maH-O(\ln n).
~~~

Indeed $3aH\le(\ln2)/68<\tfrac12\ln(49/48)$ and the degree is preserved. The readings are a sublist of the powers of $x^a$ through position $n-1$, so the norm argument applies. For any of the selected covering lists,

~~~math
              \prod_{j\in J}|E_{a_j}|\ge p^{1+1/(4D)} .                \tag{6}
~~~

For this use $w\ge D+1$ and the lower endpoint in (5), since $(1-1/(100D))(D+1)/(D+2/3)>1+1/(4D)$.

Put $Q=\mathop{\rm lcm}(1,\ldots,U)$ and $r=\lfloor l/Q\rfloor$. These parameters ensure shifts by a **common scalar** even at different powers. For $c=0,1,2$ use independently chosen shifts $h_c$ uniform on $0,\ldots,r$. In slot $j$ allow the positions

~~~math
                  c+3(Q/a_j)h_c+3i,\qquad 0\le i\lt m .
~~~

The three sets are disjoint and lie below $3(m+l)$. In each, choose a reading uniformly from $E_{a_j}$ and multiply it by $x^{a_j c+3Q h_c}$. All choices of readings are independent. One can fix one binary representative per reading in advance.

Let $\sigma_a$ be uniform on $E_a$. For a fixed list define

~~~math
    P_{y,c}(\xi)=\prod_{j\in J}|\widehat\sigma_{a_j}(x^{a_j c} y^j\xi)|^2,
               \qquad W_{y,c}=\sum_{\xi\ne0}P_{y,c}(\xi).
~~~

As in the [polynomial collision estimate](mixing-ordinary-words-on-a-geometric-list-of-dilates.md#counting-collisions-in-selected-columns), (6) gives $\mathbb E_y W_{y,c}\le 2R+p^{-1/(4D)}$. The factors $x^{a_jc}$ are all nonzero, so the difference polynomial on two unequal tuples remains nonzero. Exclude all $y$ at which some $W_{y,c}>n^{1/4}$ for any of these lists. The number of lists is $O_D((R+1)^{D+1})$, so the excluded proportion is at most

~~~math
             O_D((R+1)^{D+2}n^{-1/4})=O_D(n^{-3/20}).
~~~

Fix a remaining $y$. Let $\lambda_c$ denote the law of the sum across the slots of the readings at residue class $c$, including their factors $y^j$ and the common random shift. By Jensen,

~~~math
             |\widehat\lambda_c(\xi)|^2\le\frac1{r+1}
                           \sum_{k=0}^r P_{y,c}(x^{3Qk}\xi).
~~~

Over nonzero frequencies this gives a squared norm at most $W_{y,c}$ and a squared maximum at most $W_{y,c}/(r+1)$, since $3Qr\le 3l$ is below the order of $x$. Use the maximum bound on one class and Cauchy–Schwarz on the other two. As $r\gg_D n$ for large $n$,

~~~math
      \sum_{\xi\ne0} \prod_{c=0}^2|\widehat\lambda_c(\xi)|
             \le\frac{(W_{y,0} W_{y,1} W_{y,2})^{1/2}}{\sqrt{r+1}}
             \ll_D n^{-1/8}.
~~~

Fourier inversion now gives every target probability at least $1/(2p)$ in the combined sum. Conditional on the shifts and the choices at classes one and two, any prescribed tuple of slot values has probability at most the reciprocal product in (6), by independence at class zero. Thus every target has at least $\tfrac12 p^{1/(4D)}\ge p^{1/(5D)}$ distinct tuples.

Finally every slot has used exactly $3b$ ones. The fixed tail starting at $3(m+l)$ has enough positions for any of the additional counts $k_j-3b$. Indeed these counts are between $0.004n/D-O(1)$ and $0.006n/D+O(1)$ and the tail has at least $0.007n/D$ positions. Add one prescribed set of the required size in this tail for each slot. These translations preserve distinct tuples and just change the target. This works simultaneously for all allowed counts without increasing the exceptional proportion. Combining the two exceptional sets proves $\mathcal P_D$ and hence (4).

## What must be excluded

The sharp transition uses the same ordinary powers at a single prime, with ties between different binary words already identified. If the uniform gap fails, (3) holds for each prescribed $D$ somewhere, hence the full family $\mathcal P_D$ occurs at every sufficiently large bit length for that $D$. The converse numerical implication (4) requires exclusion for just one fixed $D$ along an unbounded sequence of bit lengths. Having a finite test at each length does not by itself exclude that family.
