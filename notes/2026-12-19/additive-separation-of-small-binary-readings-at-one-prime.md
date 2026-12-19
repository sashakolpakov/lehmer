# Additive separation of small binary readings at one prime

Suppose several multipliers have small sets of ordinary binary sums. How small can the sum of these sets be if we choose a separate word for each multiplier? Up to the limit imposed by the field size, their logarithmic sizes add with relative error tending to zero. We require a test on pairs of short powers. The assertion holds simultaneously for all such families outside a single sparse set of primes.

This applies to the original bit length. It needs no restriction on the constant term of a match series, on the number of multipliers, or on the degrees of their lifts.

## Statement in the prime field

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and

~~~math
    B(y)=\left\{\sum_{j=0}^{n-1} e_jy^j:e_j\in\{0,1\}\right\}
           \subseteq\mathbb F_p,\qquad
    s(y)=\frac{\ln|B(y)|}{n}.
~~~

Take a nonempty family $Y$ of multipliers of order at least $n$ such that

~~~math
       y^a\ne z^b\qquad
       (y,z\in Y,\ y\ne z,\quad 1\le |a|,|b|\le n^6).               \tag{1}
~~~

Negative powers are allowed. Put $s=\max_{y\in Y}s(y)$ and $T=\min(\ln p,n\sum_{y\in Y}s(y))$.

**Theorem.** There are absolute constants $c,C,s_0>0$. For every sufficiently large $n$, after excluding at most $2^n\exp(-n/\ln n)$ primes of bit length $n$, every family as above with $s\le s_0$ satisfies

~~~math
  \boxed{\displaystyle
      \left(1-Ce^{-c s^{-1/3}}-\frac{C}{\ln n}\right)T
        \le \ln\left|\sum_{y\in Y} B(y)\right|\le T .}                \tag{2}
~~~

If $T\le(\ln p)/2$ the term $C/\ln n$ can be dropped. For the same primes and families the lower bound holds for the collision entropy of a sum of independent variables, one uniform on each **set of distinct readings** $B(y)$. It also holds with $T$ replaced throughout by the smaller quantity

~~~math
       T_2=\min\left(\ln p,\sum_{y\in Y}-\ln\Pr(X_y=X_y')\right),
~~~

for the collision entropy of the sum of independent **fair binary words** $X_y$ evaluated at $y$. Here primes on variables denote independent copies. Collision entropy means the negative natural logarithm of the probability that two independent copies agree.

In particular, if $s\to0$ then the answer in logarithmic size is $(1+o(1))T$ even for families chosen after seeing the prime. The estimate at saturation gives $p^{1-o(1)}$ readings. It gives no claim of covering every residue.

## Lifts and power relations

For each $y$ use [Theorem 2 on the largest atom](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#returning-to-every-prime). It supplies a nontorsion algebraic unit $\alpha$ reducing to $y$, of degree $d$ and log Mahler measure $H$ with

~~~math
         H\ll s(y),\qquad d\ll ns(y),\qquad
         H\gg(\ln(3d))^{-3}.                                         \tag{3}
~~~

The last estimate is the [degree lower bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length). Take $s_0$ small enough that $H\le1$ and $d\le n$. Choose one prime over $p$ in the compositum of the splitting fields. Since each polynomial splits there and has $y$ as a root modulo $p$, we can choose the conjugate reducing to $y$ at this common prime.

Two chosen lifts $\alpha,\beta$ are multiplicatively independent. Indeed if they are dependent, use $K=\mathbb Q(\alpha,\beta)$ of degree $D\le n^2$. Modulo roots of unity, the units of $K$ on their common rational line form an infinite cyclic group. To see this, identify the class of $\alpha$ with $1$ on that line. The absolute logarithmic height is then the absolute value of the coordinate times $h(\alpha)$. Only finitely many classes have bounded height, by the coefficient bound in bounded degree. The resulting discrete subgroup of the rationals has a positive generator.

Represent that generator by a unit $\gamma$. By the last estimate of (3) for $\gamma$, its height is at least $c/(D\ln^3(3D))$. Since $h(\alpha)\le1/d_\alpha$, where $d_\alpha$ denotes its degree, and $D/d_\alpha\le d_\beta\le n$ with the same bound on exchanging the two, $\alpha,\beta$ are powers of $\gamma$ with nonzero exponents of magnitude $O(n\ln^3(3n))$, times roots of unity. Those roots have common order dividing the order of the torsion group in $K$, at most $2D^2$ since $\varphi(l)^2\ge l/2$. Cross multiplication and removal of torsion give equality of two nonzero powers with exponents of magnitude $O(n^5\ln^3(3n))\le n^6$. Reduction contradicts (1).

## How many additive dependencies can the fields have?

Consider a list of lifts in order of nondecreasing degree. Write $K_i=\mathbb Q(\alpha_i)$, $d_i=[K_i:\mathbb Q]$, $H_i=\ln M(\alpha_i)$ and $s_i=s(y_i)$. For now suppose $\sum_i s_i\le C_0$ for an absolute constant. By (3),

~~~math
           i\ll\ln^3(3d_i),\qquad \sum_i d_i\ll n.                   \tag{4}
~~~

Define a rational vector space, which need not be a field,

~~~math
           V_i=K_i\cap(K_1+\cdots+K_{i-1}),\qquad
           r_i=\dim_{\mathbb Q} V_i ,
~~~

with $V_1=0$. We claim

~~~math
                       r_i\ll \ln^{36}(3d_i).                        \tag{5}
~~~

For the first $i$ fields let $L$ be their compositum. In each complexified field use coordinates indexed by embeddings, with the mean square norm. Inclusion into $L$ is isometric since each embedding has the same number of extensions. Form the sum map from the orthogonal direct sum of these spaces into the complexification of $L$. Its Gram matrix $G$ has identity diagonal blocks. In orthonormal coordinates, an entry of block $(j,k)$ is zero if the two embeddings have no common extension and otherwise equals

~~~math
             \frac{\sqrt{d_jd_k}}{[K_jK_k:\mathbb Q]} .
~~~

Indeed a compatible pair specifies an embedding of the two-field compositum uniquely. There are precisely $[K_jK_k:\mathbb Q]$ compatible pairs. The kernel projects onto the complexification of $V_i$ in the last component. Therefore

~~~math
      r_i\le\dim\ker G\le\mathop{\mathrm{tr}}((G-I)^2)
           =\sum_{\substack{j,k\le i\\j\ne k}}
                     \frac{d_jd_k}{[K_jK_k:\mathbb Q]} .             \tag{6}
~~~

For $D=[K_jK_k:\mathbb Q]$, [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=5) gives
$D(H_j/d_j)(H_k/d_k)\ge(33600\ln(3D))^{-36}$. Each term in (6) is $O(H_jH_k\ln^{36}(3d_i))$, proving (5) since $\sum_{j\le i}H_j\ll\sum_{j\le i}s_j\le C_0$. This uses independence of pairs only.

## The size of a fiber

In the coordinates of the $d_i$ embeddings, the orthogonal projection onto the complexification of $V_i$ has every diagonal entry equal to $r_i/d_i$. Indeed the Galois group of a normal closure permutes the embeddings by composition on the left. The inclusion maps above commute with the simultaneous permutations, so the image of the kernel on the last component is invariant. Transitivity and the trace give the assertion. This is an assertion about the whole complexified subspace, even when the individual fields are not normal.

Consider all differences $u$ of two binary readings at $\alpha_i$ that lie in $V_i$. They are algebraic integers satisfying

~~~math
   |\sigma u|\le n e^{n\lambda_\sigma},\qquad
   \lambda_\sigma=\ln^+|\sigma\alpha_i|,\qquad
   \sum_\sigma\lambda_\sigma=H_i .
~~~

Their number is at most

~~~math
              (3n)^{r_i}\exp(n H_i r_i/d_i).                         \tag{7}
~~~

To verify the bound use the real space of embedding vectors with conjugate entries at conjugate embeddings and real entries at real embeddings. Use the sum of squared absolute coordinates for the squared norm. Distinct points are separated by at least $\sqrt{d_i}$ by the nonzero integral norm of their difference. On our $r_i$-dimensional real subspace take the ellipsoid

~~~math
              \sum_\sigma e^{-2n\lambda_\sigma}|u_\sigma|^2
                                  \le n^2 d_i .
~~~

Its semiaxes are all at least $n\sqrt{d_i}$. For an orthonormal column basis $U$ of the subspace, the determinant of its restricted quadratic form is at least

~~~math
  \det(U^*\mathop{\mathrm{diag}}(e^{-2n\lambda_\sigma})U)
         \ge\exp\left(-2n\sum_\sigma
                         \lambda_\sigma (UU^*)_{\sigma\sigma}\right)
         =e^{-2n H_i r_i/d_i}.
~~~

Indeed Cauchy–Binet gives a weighted mean of exponentials with weights the squared absolute maximal minors of $U$. They sum to one, and the sum of weights using any row is its squared norm, by changing the corresponding diagonal entry from one to a variable. Apply Jensen. The matrix is real on a basis of the real space, whose complex span is the invariant space above. Balls of radius $\sqrt{d_i}/2$ at our points have disjoint interiors and lie in the ellipsoid dilated by $1+1/(2n)$. Comparing volumes gives (7), including the trivial case $r_i=0$.

Fix a total sum of algebraic readings. The possible last readings differ by elements of $V_i$. After fixing one such reading, repeat with the preceding fields. Thus the log of the maximum number of tuples giving any one total is at most

~~~math
  E=\sum_i r_i\left(\ln(3n)+\frac{nH_i}{d_i}\right)
              \ll e^{-c s^{-1/3}} n\sum_i s_i.                       \tag{8}
~~~

For the second term use $\ln(3d_i)\gg s_i^{-1/3}$ and (5). For the first term, $r_i\ln(3n)/(ns_i)\ll\ln^{40}(3n)/n$ by (3), which is also absorbed after decreasing $c$.

If we put any independent laws on the algebraic readings, Cauchy–Schwarz on each fiber shows that the collision probability of their sum is at most $e^E$ times the product of their collision probabilities.

## One exceptional set before choosing the family

We work simultaneously with every ordered tuple of units of log measure at most one with at most $C_1\ln^3(3n)$ entries and total degree at most $C_1 n$, for a sufficiently large fixed $C_1$. By the [bounded measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), there are at most

~~~math
                         \exp(C_2 n/\ln n)                           \tag{9}
~~~

such tuples, counting choices of conjugates. Indeed the logarithmic cost per degree $d$ is $O(d/\ln(2d))$. Sum separately below and above $\sqrt n$. Choosing degrees and roots costs $O(\ln^4(3n))$ in the logarithm.

First, each separate word can be treated without any identifications. The [bound on merged readings (5)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#an-additive-gain-at-every-eligible-prime) for our choice of lift gives at most $\exp(2ns(y))$ different algebraic readings. Indeed its extra log cost is $D e^{-n/(16D)}$ with $D\le1536ns(y)$. For every candidate unit in (9) with at most $\exp(2ns_0)$ readings, discard primes dividing the norms of any nonzero differences of these readings. Each norm has log absolute value at most $d\ln n+nH=O(n\ln n)$. This discards at most $\exp(4ns_0+O(n/\ln n))$ primes. For all remaining primes the two individual laws in the statement are reductions of the corresponding algebraic laws with exactly the same collision probabilities.

Next, for each tuple and either choice of law, take two independent sums of readings over the tuple. Let $R_p$ be the probability that the difference is nonzero in the compositum but its absolute norm is divisible by $p$. This controls every extra collision at every choice of reduction at once. The compositum has degree at most $\prod_i d_i\le\exp(O(\ln^4(3n)))$. Every conjugate of the difference has modulus at most $2kn e^n$ for a tuple of size $k$. Each fixed nonzero difference therefore contributes at most $\exp(O(\ln^4(3n)))$ primes of bit length $n$. Averaging over words gives

~~~math
                    \sum_{2^{n-1}\lt p<2^n} R_p
                              \le\exp(O(\ln^4(3n))).
~~~

Discard primes with $R_p>2^{-n}\exp(C_3 n/\ln n)$ for any tuple and law. By (9) and Markov's inequality, choosing $C_3>C_2+3$ suffices for the total exception bound in the statement. The laws used here were fixed in characteristic zero, independently of the prime.

## Proof of the theorem

For either kind of randomness let $a_i$ be the individual collision entropy divided by $n$. Then

~~~math
                      s_i/96\le a_i\le s_i .
~~~

For the uniform law on distinct readings $a_i=s_i$. For the word law use the [support and largest atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), since the collision probability is at most the largest atom.

Retain a prefix of the ordered list through the first index with $n\sum a_i\ge\ln p$, or the entire list if no such index exists. Convolution with the remaining laws cannot increase the collision probability, by convexity of the squared norm. On this prefix $\sum s_i\le96(\ln 2+s_0)$, so (4) and (9) apply. With $A=n\sum a_i$ over the prefix, (8) and the exception bound show that the modular collision probability is at most

~~~math
             \exp(-A+Ce^{-c s^{-1/3}} A)
                    +2^{-n}\exp(C_3 n/\ln n).
~~~

If $A\ge(\ln p)/2$, taking negative logarithms gives the claimed bound with $\min(A,\ln p)$. If $A\le(\ln p)/2$ the second summand is exponentially small relative to the first, and its effect is absorbed by the first error using (3). For any law on a finite set the collision entropy is at most the log of its support. The upper bound in (2) follows just by counting tuples and residues.

The proof of (2) for support alone can also use the uniform law on the algebraic reading sets, skipping the individual exclusions entirely. Their sizes are at least the corresponding modular sizes by reduction.

## A consequence for a prescribed family size

Fix a sufficiently small absolute $\eta>0$. On the same primes, if a separated family of $k$ multipliers satisfies

~~~math
                      \left|\sum_{y\in Y}B(y)\right|\le p^\eta ,
~~~

then $\sum_y\ln|B(y)|\le 2\eta\ln p$. Indeed each individual set embeds by translation in the sum, so (2) applies for $\eta\ln2\le s_0$. At least half the multipliers have $|B(y)|\le p^{4\eta/k}$. This conclusion uses only the size of the combined set and (1).

For an earlier result with several roots of the same polynomial see the [case of Salem conjugates](../2026-12-09/when-subset-sums-at-distinct-salem-conjugates-fill-a-prime-cycle-in-exponent.md). Here the fields may be unrelated and the multipliers may vary with each prime. Establishing a lower bound on a single $s(y)$ independent of the prime remains open.
