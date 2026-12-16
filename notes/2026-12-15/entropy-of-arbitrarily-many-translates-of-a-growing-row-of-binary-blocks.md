# Entropy of arbitrarily many translates of a growing row of binary blocks

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`Y(x)`$ the number of ordinary binary subset sums of the first $`n`$ powers of $`x\in\mathbb F_p^\times`$. Put $`g(x)=n^{-1}\log Y(x)`$ and $`D=\lfloor n/(\log n)^4\rfloor`$. For positive integers $`s,k`$ and a stride $`R\ge k`$ put

~~~math
 B_R=\{i+jR:0\le i<k,\ 0\le j\le s\},\qquad L=(s+1)k.
~~~

Thus one copy of $`B_R`$ has $`s+1`$ blocks and $`L`$ sites. A packing consists of any $`t\ge1`$ pairwise disjoint translates of this site set contained in $`[0,n)`$. The positions between occupied sites are available to other copies. On their union place independent fair binary digits. Write $`Y_{\rm pack}`$ for the support and $`K_{\rm pack}=1/\sum_z\Pr(z)^2`$ for the inverse collision probability of their ordinary sum at the indicated generator.

**Theorem.** On a set of primes of relative density one, every sufficiently slow generator $`x`$ of order $`r\ge n`$ at a sufficiently large prime admits a generator $`y`$ of the same subgroup at that prime with

~~~math
 g(y)\le g(x)+Ce^{-c/g(x)}
                     +O\big((\log\log n)/(\log n)^3\big).
 \tag{1}
~~~

Choose this $`y`$ just once. Uniformly over integers $`s\ge1`$, $`1\le k\le N`$ satisfying

~~~math
 sN+k\le n,\qquad 6s^{3/2}\sqrt{Nk}\le D,\qquad
 g(x)\le c_0\left(\frac{\log\log(4+s)}{\log(4+s)}\right)^3,          \tag{2}
~~~

all but at most $`s(4s^2k+1)(2k+1)`$ integer strides $`k\le R\le N`$ have the following property. At the chosen generator $`y`$, **every packing**, with any number $`t`$ of copies and any positions, satisfies

~~~math
         Y_{\rm pack}\ \ge\ (t+1)^L,\qquad
         K_{\rm pack}\ \ge\
              \left(\frac{4^t}{\binom{2t}{t}}\right)^L.               \tag{3}
~~~

In particular the Shannon entropy is at least $`L\log(4^t/\binom{2t}{t})`$. The exceptional count does not grow with the number of translates. For each good stride the underlying $`L`$ native powers are linearly independent over the rationals, allowing coefficients of **unbounded** height in this independence statement. The assertions in the prime field concern the actual binary words.

There is a positive-rate test purely in the cyclic group. Fix $`s,k,N`$ meeting the first two conditions in (2). If **every generator of an eligible order** has more than $`s(4s^2k+1)(2k+1)`$ strides at which some packing violates either bound in (3), then the minimum ordinary rate at that order is at least

~~~math
             c_1\left(\frac{\log\log(4+s)}{\log(4+s)}\right)^3.       \tag{4}
~~~

In particular this is a positive constant at each fixed block count. The violating number of copies and their locations may change at every stride and generator. The constants in (1), (2) and (4) are absolute. Whenever the minimum at an order tends to zero, a minimizing generator and its representative in (1) have rate ratio tending to one. The preceding three-block estimate concerned the absence of individual signed collisions and gave a separate assertion at each fixed arithmetic block count. Here the row count can grow, and even a packing with collisions must meet the entropy bound. [Earlier placement and function-field degree bounds](the-separations-in-genuine-three-block-collisions-of-ordinary-binary-words.md)

## A degree bound with the growing block count

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d>6s^{3/2}\sqrt{Nk}`$. Say that a stride is exceptional if the $`L`$ powers at $`B_R`$ are linearly dependent over $`\mathbb Q`$. For each exceptional stride choose one rational relation, remove the outside zero rows and divide off its lowest power of the stride variable. This gives

~~~math
       F_i(\alpha,\alpha^{R_i})=0,\qquad
        1\le\deg_Z F_i\le s,\quad \deg_T F_i<k,\quad F_i\in\mathbb Z[T,Z].
~~~

The top and bottom $`Z`$-coefficients are nonzero at $`\alpha`$ because they have $`T`$-degree below $`k<d`$. No upper bound on their coefficients is needed. At one fixed place over $`T=\alpha`$ choose a root $`z_i`$ of $`F_i(T,Z)`$ specializing to $`\alpha^{R_i}`$. The leading and constant coefficients are units there, so one obtains the entire list of specialized roots by reducing the factorization into linear factors. All conjugates of each chosen branch are finite and nonzero at every place above this point.

Let $`e_i=[\mathbb Q(T,z_i):\mathbb Q(T)]\le s`$. The normalized function-field height of every conjugate of $`z_i`$ is at most $`k/e_i`$. This height is pole degree on the curve over $`\overline{\mathbb Q}`$ divided by the degree of its map to the $`T`$-line. To verify the denominator, the primitive irreducible polynomial over $`\mathbb Q`$ for this branch divides $`F_i`$, so its bidegrees are at most $`(k,e_i)`$ and its $`Z`$-degree is exactly $`e_i`$. Its absolute irreducible factors are Galois conjugate, with equal bidegrees. For a nonconstant branch the ratio of the two degrees of its absolute factor is exactly the normalized height: the unnormalized degree of its pole divisor is the degree of the function field over $`\overline{\mathbb Q}(z_i)`$. A constant branch has height zero. The height is invariant under finite extension and inversion and is subadditive under products. [Degrees under finite pullback](https://stacks.math.columbia.edu/tag/0AYZ) · [Choosing branches at one place](the-separations-in-genuine-three-block-collisions-of-ordinary-binary-words.md#specializing-the-branches-and-bounding-their-rank)

The classes of all the chosen functions have rank at most one modulo algebraic constants and rational powers of $`T`$. Otherwise two independent classes exist. Put $`Q=\lceil\sqrt{sN/k}\rceil`$. Two of the $`(Q+1)^2`$ sums $`iR_1+jR_2`$ with $`0\le i,j\le Q`$ differ by $`\Delta=uR_1+vR_2`$ with $`|\Delta|\le2N/Q`$, $`|u|,|v|\le Q`$ and $`(u,v)\ne(0,0)`$. The function $`z_1^u z_2^v T^{-\Delta}-1`$ is nonzero and has zero specialization. Its norm to $`\mathbb Q(T)`$ is regular and zero at $`\alpha`$ because every conjugate is regular there. Hence its rational numerator degree is at least $`d`$. Its pole degree is at most

~~~math
 e_1e_2\big(Qk/e_1+Qk/e_2+2N/Q\big)
     \le 2s k Q+2s^2N/Q
     \le 6s^{3/2}\sqrt{Nk}.
~~~

Here subtraction of one adds no poles, there are at most $`e_1e_2`$ conjugates in the norm, and $`Q\le2\sqrt{sN/k}`$. This contradicts the native degree. The gain of $`\sqrt{s}`$ over using only the individual upper bound $`k`$ on branch heights is helpful when the row count varies.

## A common field without raising to a factorial power

Set $`K_0=\overline{\mathbb Q}(T)`$. If there is a nonmonomial branch, choose one $`z_0`$ and put $`E=K_0(z_0)`$, so $`[E:K_0]\le s`$. For each nonmonomial branch $`z_i`$, rank one gives $`z_i^a z_0^b=cT^j`$ for integral $`a,b\ne0,j`$ and constant $`c`$, after clearing the monomial denominator. Every conjugation fixing $`E`$ multiplies $`z_i`$ by an $`a`$th root of unity. Those multipliers form a finite subgroup since the constants are fixed. Its size is the orbit size $`m_i=[E(z_i):E]\le e_i`$. Consequently $`z_i^{m_i}\in E`$. For a monomial branch $`z_i=c_iT^{q_i}`$ one can use the denominator of $`q_i`$ as $`m_i\le e_i`$. In particular $`m_0=1`$.

There are two integer-normalized places $`v,w`$ of $`E`$ such that the integer $`a_0=v(T)w(z_0)-w(T)v(z_0)`$ is nonzero. Otherwise the divisor of $`z_0`$ would be proportional to that of $`T`$, making some power of $`z_0`$ a constant times an integer power of $`T`$. Give each branch the integer label

~~~math
          a_i=v(T)w(z_i^{m_i})-w(T)v(z_i^{m_i}).
~~~

The pole degree of $`z_i^{m_i}`$ on $`E`$ is at most $`s m_i k/e_i\le sk`$, as is its zero degree. Also $`|v(T)|,|w(T)|\le s`$. Thus $`|a_i|\le2s^2 k`$. There are at most $`s(4s^2k+1)`$ possible slopes $`a_i/m_i`$, even when all the original algebraic branches belong to different fields.

Fix a place above zero normalized to give $`T`$ order one, and let $`q_i`$ be the order of $`z_i`$ there. Then $`|q_i|\le k`$: at least two terms of different $`Z`$-degree tie for minimum valuation in its defining polynomial, and the nonzero coefficient polynomials have orders between zero and $`k-1`$. The divisor of $`f_i=z_i^{m_i a_0}z_0^{-a_i}`$ is rationally proportional to that of $`T`$ by the rank statement and the determinant labels. The proportionality factor is $`m_i a_0q_i-a_i q_0`$. Clearing its denominator $`u`$ makes $`f_i^u T^{-u(m_i a_0q_i-a_iq_0)}`$ a constant. This constant has degree at most $`s^2`$ over $`\mathbb Q`$ since it belongs to $`\mathbb Q(T,z_i,z_0)`$. Specializing at the original place makes it an integer power of $`\alpha`$.

If $`\log M(\alpha)<c(\log\log(4+s)/\log(4+s))^3`$ with a sufficiently small absolute $`c`$, a nonzero power of $`\alpha`$ cannot have degree at most $`s^2`$. Indeed if $`K=\mathbb Q(\alpha^t)`$ had such degree, the relative norm $`\gamma=N_{\mathbb Q(\alpha)/K}\alpha`$ would be a nontorsion unit there since $`\gamma^t=(\alpha^t)^{[\mathbb Q(\alpha):K]}`$. Taking positive parts in the embedding products gives $`\log M(\gamma)\le\log M(\alpha)`$. Voutier's bound at degrees through $`s^2`$, with bounded-degree finiteness, gives the claimed exclusion; altering an absolute constant handles the range where the elementary logarithmic function is not monotone. [Voutier's explicit degree bound](https://arxiv.org/abs/1211.3110)

The exponent obtained on specialization must therefore vanish. With $`\eta=(R_0-q_0)/a_0`$ this says

~~~math
                   R_i=q_i+(a_i/m_i)\eta .
~~~

If all branches are monomials, specialize $`z_i^{m_i}T^{-m_i q_i}`$ directly to get $`R_i=q_i`$ and take $`\eta=0`$. Each allowed slope thus accounts for at most $`2k+1`$ integer strides. This proves the exceptional count in the theorem for the native row.

## Keeping every fair binary sum in a packing

At a good stride write $`B`$ for the $`L`$ associated native elements. In a packing, each translate supplies a nonzero scalar multiple of the same $`L`$ independent elements. More generally the following estimates work for any $`t`$ indexed families of $`L`$ rationally independent vectors in a common rational vector space.

For the support, a finite vector list has at least as many subset sums as independent indexed subfamilies. Delete one vector and compare with contraction along its line; adding it increases the number of sums by at least one in each nonempty projected fiber. Induction gives the assertion. After selecting $`j<L`$ independent entries, each of the $`t`$ families offers at least $`L-j`$ entries outside their span. This gives at least $`t^j\binom Lj`$ independent subfamilies of each size $`j\le L`$ by ordered sampling and division by $`j!`$, including the empty set. Summation gives $`(t+1)^L`$. [Deletion and contraction for subset sums](../2026-12-13/when-collisions-between-two-binary-blocks-determine-the-shift.md#exact-lifting-of-every-collision-across-the-two-blocks)

For the fair collision probability use Fourier inversion on the compact dual of the additive lattice generated by all the vectors. At one vector $`v`$ the collision factor is $`f(\chi(v))=\cos^2(\pi\chi(v))`$ for a character written additively modulo one. Apply Hölder to the $`t`$ products of $`L`$ factors, using exponent $`t`$ for each. On each individual family, all $`L`$ phases are independent uniform circle variables: all nonzero integer combinations of the entries are nonzero vectors, so their characters have integral zero. The resulting upper bound is

~~~math
       \left(\int_0^1\cos^{2t}(\pi u)\,du\right)^L
                  =\left(4^{-t}\binom{2t}{t}\right)^L .
~~~

The number of translates has no cutoff here. These two vector-list bounds are sharp for repeated copies of the same rational basis. [Independent-basis Fourier comparison](../2026-12-09/the-collision-law-on-random-subsets-of-prescribed-power-bases.md#a-deterministic-bound-for-each-list)

It remains to transfer this calculation when a packing occupies even the full original width. On a dyad $`X=2^{n-1}<p<2X`$ use all monic irreducible unit labels of degree at most $`n`$ and log measure at most one, a catalogue of size $`\exp(O(n/\log n))`$. For each label stop at the first width through $`n`$ whose native support exceeds $`X^{1/4}`$, or at $`n`$ in the absence of a crossing. Choose one word per distinct stopped endpoint, at most $`2X^{1/4}`$ in total per label. Every nonzero difference has norm logarithm $`O(n\log n)`$. Sieving its prime divisors for each pair and each label removes $`X^{1/2+o(1)}`$ primes on the dyad. At a remaining prime, for every marked label and residue of support at most $`X^{1/4}`$, the stopped support injects. No earlier crossing can have occurred, because the smaller-width modular support is contained in the full support. Native and modular words give exactly the same equality partition at width $`n`$. The same holds on each subset of sites by padding with zeros. [Endpoint stopping argument](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Use the same-order degree crossing with target $`D`$: keep the supplied generator if its small-measure marked degree already exceeds $`D`$, and otherwise take successive roots at a prime $`\ell\le\log\log n`$ coprime to $`p-1`$ until the first degree exceeding $`D`$. The requisite prime exists on a set of relative density one. At the crossing the degree is at most $`\ell D`$ and the log measure never increases. The starting measure is at most $`g(x)+Ce^{-c/g(x)}\le2g(x)`$ at small rates. The native support upper bound $`(Cn)^{\ell D}e^{n\log M(\alpha)}`$ gives (1) when a change was needed. For sufficiently small starting rates the resulting modular support is below $`X^{1/4}`$, so the fixed full-width sieve applies. The chosen unit has degree greater than $`D`$ for the rank argument and satisfies the required low-measure bound by (2). The known eligible lower bound $`g(x)\gg(\log\log n/\log n)^3`$ makes the additive error in (1) relatively negligible on vanishing sequences. This proves (1)–(4). [Degree crossing, support bound and comparison of rates](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md)

A packing can cover nearly all original sites. If $`R`$ is a good stride just below $`n/(s+1)`$, choose $`t=\lfloor R/k\rfloor`$ starts $`0,k,\ldots,(t-1)k`$ for its translates. They occupy $`(s+1)tk\ge(s+1)(R-k)`$ distinct sites within $`[0,n)`$. Such a good stride exists in any tested interval there containing more integers than the exceptional count. The bound on collision entropy per occupied site is $`t^{-1}\log(4^t/\binom{2t}{t})`$, asymptotic to $`\log(\pi t)/(2t)`$. For growing $`t`$ this still leaves a gap to uniform positive growth per site of the full word.
