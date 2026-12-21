# Near-injectivity on unions of stride classes

For an odd prime $p$, put $n=\lceil\log_2p\rceil$, $`[n]=\{0,\dots,n-1\}`$, and take $x\in\mathbb F_p^\times$ of order at least $n$. Write $m=m_x(n)$ for the largest number of sites in $[n]$ on which all binary sums of the powers of $x$ are distinct. All readings below use the original multiplier in this one interval.

We give a uniform result on the branch $m=o(n)$. Three consequences for any such sequence are as follows.

* At every fixed $A>3$, a positive fraction of the **integer** strides $q$ in $[(\ln n)^A,2(\ln n)^A]$ have almost maximal binary entropy on every subset of every residue class. The error tends uniformly to zero per site. We bound the largest atom.
* One can partition the original sites into periodic sets with the same property. The partition allows independent permutations in different residue classes. More generally we can combine progressions with different strides, using independence over subfields. We give a sufficient condition for such combinations and a sharp order of magnitude for how many sites it can certify.
* Among **all** $1\le q\le n$, at most $n^{o(1)}$ strides need be excluded from the first conclusion about individual classes.

The same estimates bound the multiplicities of the sums with growing digit alphabets. The results allow any sequence of primes and eligible multipliers with $m=o(n)$. An input with $m\ge c n$ already has at least $2^{cn}$ sums and largest binary atom at most $2^{-cn}$ by conditioning on the remaining sites.

## One lift and all the admissible unions

Use the [simultaneous lift and lattice cost bound (6)](linear-additive-dimension-in-an-ordinary-power-window.md#testing-every-subset-simultaneously) at width $n$. For all sufficiently late inputs on the stated branch, there is one nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$. Write

~~~math
  d=[\mathbb Q(\alpha):\mathbb Q],\quad H=\ln M(\alpha),\quad
  K_q=\mathbb Q(\alpha^q),\quad e_q=[\mathbb Q(\alpha):K_q],\quad
  H_q=\ln M(\alpha^q)=\frac q{e_q}H,\quad T=\frac{n}{1000m}.
~~~

Here $M$ is the Mahler measure of the minimal polynomial. The formula for $H_q$ follows by grouping the conjugates according to their $`q`$th powers. The [degree and measure estimates at the same lift](linear-additive-dimension-in-an-ordinary-power-window.md#a-stride-and-its-independent-residue-classes) give

~~~math
       H\ll m/n,\qquad
       d\ll m\big((m/n)\ln(n/m)\big)^{1/3}=o(m).                     \tag{1}
~~~

The [degree lower bound](../2026-12-18/the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $H\gg(\ln_2 n/\ln n)^3$, with $\ln_2 n=\ln\ln n$. In particular $T\to\infty$.

Fix a real $2\le v\le T$. For any positive integer $q$ with $H_q\ge v$ and any $0\le a<q$, allow a set of sites in the class $a\bmod q$. Associate to it the rational vector space

~~~math
                            \alpha^a K_q\subseteq\mathbb Q(\alpha).
~~~

We also allow a single site $i$ with associated rational line $\mathbb Q\alpha^i$. Call a union of these sets admissible at $v$ if the associated spaces form a direct sum over $\mathbb Q$. The sets must then be disjoint, since any shared site would give a common nonzero vector. All their subsets remain admissible.

For a mask $I\subseteq[n]$, let $F_B(I)$ be the maximum number of words in $`\{0,\ldots,B-1\}^I`$ having the same sum modulo $p$, for any integer $B\ge2$. For independent uniform digits the largest probability is $F_B(I)/B^{|I|}$.

**Theorem.** Simultaneously for every $v$ in the given range, every admissible $I$ and every $B\ge2$,

~~~math
 \boxed{\displaystyle
      \ln F_B(I)
        \le |I|\left(\tfrac12e^{-2T}\ln B+C B^2 v e^{-2v}\right).}     \tag{2}
~~~

The constant $C$ is absolute. Consequently the negative log of the largest atom and the log support are both at least $|I|\ln B$ minus the right side. For $v\to\infty$ and $2\le B\le e^v/v$, the loss is $o(|I|)$ uniformly. Moreover, **every** nonzero integer relation at $x$ supported on $I$ has Euclidean norm at least $e^v/\sqrt2$. Thus all the words are distinct whenever $|I|(B-1)^2<e^{2v}/2$.

## Proof of the fiber estimate

For $y=x,\alpha$ let $\Lambda_y(I)$ denote the integer lattice of relations, with congruence modulo $p$ at $x$ and equality in the number field at $\alpha$. Write

~~~math
      C_y(I,t)=\min_{L\subseteq\Lambda_y(I)}
        \big((|I|-\mathop{\mathrm{rank}}L)t+\ln\det L\big)
~~~

using Euclidean covolume in the real span, including $\det 0=1$. The simultaneous lift gives

~~~math
     0\le C_\alpha(I,t)-C_x(I,t)\le\tfrac12 e^{-2T}|I|
                   \qquad(I\subseteq[n],\ 0\le t\le T+1).            \tag{3}
~~~

For admissible $I$ we have $C_\alpha(I,v)=v|I|$. Indeed the direct sum condition makes a relation split into separate relations on the different classes and zero coefficients on the singleton sites. Consider an independent integer family of relations of rank $h$. Order the classes and the singleton sites, and within each class order the sites by increasing exponent. Use integer row operations to put a basis of the family lattice into echelon form with increasing last nonzero positions. In Gram–Schmidt order the residual of each new row is still a real linear combination of the original relations. In the class of its last nonzero position, read the coefficients at sites $a+qj$ as coefficients at powers $X^j$, filling missing entries by zero. Each original polynomial in this class is divisible over $\mathbb Q$ by the minimal polynomial of $\alpha^q$. Hence the residual polynomial is divisible over $\mathbb R$ by that same polynomial. Its leading coefficient is a nonzero integer unchanged by projection. By Jensen's inequality its coefficient norm is at least $e^{H_q}\ge e^v$. This bounds the norm of the entire residual from below. Thus the family has volume at least $e^{hv}$, proving the cost identity by comparison with the zero lattice.

For any nonzero relation $z$ at $x$ take its actual support $J\subseteq I$. Using the rank-one candidate and (3) gives

~~~math
                     \ln\|z\|\ge v-\tfrac12e^{-2T}|J|.
~~~

If $`\|z\|^2<e^{2v}/2`$, then $`|J|\le\|z\|^2`$ implies $`\ln\|z\|> v-1/4`$, a contradiction. This proves the individual estimate.

For the count take the greatest-rank minimizing lattice $L$ for $C_x(I,v-1)$, of rank $b$. Using it as a candidate at $v$ gives

~~~math
          v|I|-\tfrac12 e^{-2T}|I|\le C_x(I,v)
              \le C_x(I,v-1)+|I|-b\le v|I|-b .
~~~

Thus $b\le \tfrac12 e^{-2T}|I|$. Write $\Pi$ for projection off the span of $L$. The [quotient comparison](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons) gives that $\Gamma=e^{1-v}\Pi\Lambda_x(I)$ is weakly stable, meaning every sublattice has determinant at least one. Indeed lift any projected sublattice and adjoin $L$ in the minimization.

Subtract a fixed word of a fiber from every other word of the same fiber. Each difference has projected and rescaled norm at most $R=e^{1-v}(B-1)\sqrt{|I|}$. For any $\sigma>0$ the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives, with $c=1/(4\pi\mathrm e)$,

~~~math
  \ln\#\{z\in\Gamma:\|z\|\le R\}
      \le R^2/(2\sigma^2)
          -|I|\ln(1-\exp(-c/\sigma^2)).
~~~

With $\sigma^2=c/(2v)$ this is $O(|I|B^2 v e^{-2v})$. At each projected value the words are in a translate of a $b$-dimensional space. Restriction to some $b$ coordinates is injective there, giving at most $B^b$ words. This proves (2).

## Combining classes without reducing the estimate per site

At a single modulus $q$ one can take any classes whose representatives $a$ give independent powers $\alpha^a$ over $K_q$. In particular any $e_q$ consecutive residues work by the power basis over $K_q$, including wraparound since $\alpha^q\in K_q$. For prime powers there is more flexibility, proved below.

One can also combine different strides in a single application of (2). Start with all sites, one class at modulus one. At a current class $a\bmod h$ choose any multiple $q$ of $h$. Split into the classes $a+h j\bmod q$ with $0\le j<q/h$. Keep any children for which the $(\alpha^h)^j$ are independent over $K_q$. One may always keep any $e_q/e_h$ consecutive indices, since $[K_h:K_q]=e_q/e_h$. Use different choices of the next modulus and different stopping times at different nodes. In any finite such construction, the spaces of the terminal classes are in direct sum by induction, since each child space is in its parent space. If each terminal stride satisfies $H_q\ge v$, then (2) holds on every subset of their union. A branch can also end in a single site at any time.

Here is an estimate on the full sum over an arbitrary mask $J$ using a single prime-power stride $q$. Write $A_B(J)=|J|\ln B-\ln F_B(J)$ and denote the parenthesis on the right of (2) by $\epsilon_B(v)$. Suppose $H_q\ge v$ and $e=e_q$ divides $q$. Then

~~~math
   \boxed{\displaystyle
    A_B(J)\ \ge\ (\ln B-\epsilon_B(v))
       \sum_{a=0}^{e-1}\ \max_{0\le b\lt q/e}
                 |J\cap(a+be+q\mathbb Z)| .}                          \tag{4}
~~~

For each $a$ one can choose a maximizing residue independently of all the others. The resulting union is admissible by the next argument. Apply (2) there and condition on the remaining digits, which cannot increase the maximum probability of the selected sum.

### Arbitrary representatives at a prime power

Let $q=\ell^k$ for a prime $\ell$, and $e=e_q\mid q$. For each residue modulo $e$ choose **any** of its representatives modulo $q$, and put them in increasing order $a_1,\ldots,a_e$ in $[q]$. We show the powers $\alpha^{a_i}$ are independent over $K_q$.

The $e$ distinct embeddings of $\mathbb Q(\alpha)$ over $K_q$ take $\alpha$ to $\alpha z_j$, where $z_1,\ldots,z_e$ are distinct $`q`$th roots of unity. Dividing the corresponding evaluation rows by $\alpha^{a_i}$ reduces the required nonsingularity to $\det(z_j^{a_i})\ne0$. In integer polynomial variables $Z_j$, the determinant divided by $\prod_{i<j}(Z_j-Z_i)$ is an integer polynomial, since every linear factor divides the alternating determinant and the factors are pairwise nonassociate primes. At $Z_j=1$ for all $j$, the quotient equals

~~~math
            \det\left(\binom{a_i}{j-1}\right)_{1\le i,j\le e}
                        =\prod_{i\lt j}\frac{a_j-a_i}{j-i}.               \tag{5}
~~~

The first equality follows by expanding in $Z_j-1$ and taking the lowest possible total degree, and the second by the leading coefficients of the binomial polynomials. The integer in (5) is prime to $\ell$. Indeed at each $\ell^b\le e$ the two lists $(a_i)$ and $(i-1)$ have the same counts in every residue class, hence the same number of pairs congruent modulo $\ell^b$. For $\ell^b>e$ neither list has a congruent pair. Summing over $b\ge1$ proves equality of the valuations of numerator and denominator. In the cyclotomic integer ring modulo any prime above $\ell$, all $z_j$ reduce to one. The quotient at the $z_j$ therefore cannot vanish, and the actual Vandermonde factor is nonzero. This proves the assertion.

The same proof for prime $q=\ell$ works for any $e\le\ell$ and any $e$ distinct representatives, even if $e$ does not divide $q$. Then both valuations in (5) are zero. In particular at a prime stride one can use the $e_q$ most occupied classes in (4), replacing the whole sum there by their total occupancy.

## A partition and an upper bound for this construction

Fix $2\le v\le T$. Take the first power of two $q$ with $H_q\ge v$. It exists because $e_q\le d$. At each doubling the degree of the intermediate extension is one or two, so $e_q$ is a power of two dividing $q$ and $H_q$ stays constant or doubles. Since $H=o(1)$, we obtain

~~~math
             L=q/e_q,\qquad v/H\le L<2v/H .                          \tag{6}
~~~

For every residue modulo $e_q$, permute its $L$ representatives modulo $q$ arbitrarily among $L$ colors, one per color. The choices for different residues are independent. By (5), each color gives (2) simultaneously on every subset of its sites in $[n]$. In particular a largest color has more than $nH/(2v)$ sites. One may take $v$ fixed and sufficiently large for a uniform positive binary rate on each color, or let $v$ grow to get a loss tending to zero per site. All estimates apply also to the original binary sum on any larger mask by conditioning.

There is a sharp bound on what the direct sum condition can achieve, even with completely unrestricted choices of the strides. Let $D(v)$ be the largest size of an admissible union at $v$. We have

~~~math
         \boxed{\displaystyle
             \max\{d,nH/(2v)\}\le D(v)\le d+nH/v .}                   \tag{7}
~~~

For the lower bound use (6) and the first $d$ sites as independent singleton lines in a separate choice. For the upper bound each nonempty progression of stride $q$ uses dimension $d/e_q$. Hence the sum of $1/e_q$ over these progressions is at most one, and the total number of nonempty progressions and singletons is at most $d$. Each progression contributes at most $1+n/q$ sites and $1/q=H/(e_q H_q)\le H/(e_q v)$. This proves (7).

In particular under (1) the direct sum construction certifies only $o(n)$ sites together, including when the permitted strides range over all integers. Achieving a linear conclusion by combining these estimates would require control of additions between classes whose associated spaces overlap.

## How many strides work at the original multiplier

For individual progressions the condition needed in (2) is just $H_q\ge v$. We give two counts of these strides, always at the **same** $\alpha$ and $x$.

### A positive fraction in a polylogarithmic interval

Fix $A>3$ and choose $\theta$ with $\max(3,A/2)<\theta<A$. Put $X=(\ln n)^A$ and

~~~math
                       v=\min\{T,(\ln n)^{\theta-3}\}.
~~~

At least a fraction $\ln(A/\theta)-o(1)$ of the integers in $[X,2X]$ have $H_q\ge v$. Thus $v\to\infty$ and these strides give (2) for every submask of every single class, as well as the stated unions.

Indeed consider integers in this interval with a prime divisor $\ell$ in $[(\ln n)^\theta,X]$. Each has at most one such divisor because $(\ln n)^{2\theta}>2X$ eventually. Counting multiples and using the prime number theorem and partial summation gives their fraction as

~~~math
         \sum_{(\ln n)^\theta\le\ell\le X,\ \ell\ \mathrm{prime}}
                    \frac1\ell+O(\pi(X)/X)
                         =\ln(A/\theta)+o(1).
~~~

By the [degree-loss product bound](../2026-12-18/prime-strides-with-full-width-binary-growth-at-every-very-slow-prime.md#counting-the-prime-strides-that-preserve-degree), the product of $\ell-1$ over primes with $e_\ell>1$ is at most $d\le n$. Excluding their multiples in this count costs $o(1)$ in proportion, since there are only $O(\ln n)$ such primes and all considered divisors are at least $(\ln n)^\theta$. For a remaining divisor we have

~~~math
                  H_q\ge H_\ell=\ell H
                     \gg (\ln n)^{\theta-3}(\ln_2 n)^3 .
~~~

The inequality uses that the log measure of a power cannot decrease, since the degree loss is at most the exponent. This proves the claim.

### The entire range of strides

Let $g$ be the gcd of the positive exponents of the minimal polynomial of $\alpha$ and $H_d$ the least positive log measure of a nontorsion unit through degree $d$. For $v=\min(T,\ln n)$ the number of strides in $[1,n]$ failing $H_q\ge v$ is at most

~~~math
                 2\tau(g)(v/H_d)^2=n^{o(1)},                         \tag{8}
~~~

where $\tau$ counts divisors. Indeed the [divisor list (1)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) gives $q/\gcd(q,g)=tu$ with $1\le t\le v/H_d$ and $`u\mid2\varphi(\mathop{\mathrm{rad}}t)`$, hence $tu\le2(v/H_d)^2$. There are at most $\tau(g)$ choices for $\gcd(q,g)$. Now $v/H_d\ll(\ln n)^4$, and $g\le d\le n$ gives $\tau(g)=n^{o(1)}$ by bounding $1+b\le\ell^{\epsilon b}$ for sufficiently large primes $\ell$ and absorbing the finitely many smaller primes into a constant for each $\epsilon>0$.

At any of the successful strides, the estimates bound the fibers at $x$ even if the reduction of $\alpha^q$ has multiplicative order much smaller than that of $\alpha$ modulo $p$. No separate lower bound on the order of $x^q$ is needed.
