# The rank of the residue classes in one signed zero sum

A dependence between the powers of a lifted root can force many different first-class values in the [one-class test](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#finite-group-question). The forcing estimate works even when reduction might identify distinct mixed sums. For a minimal dependence one can prescribe exactly which classes have nonzero sums.

## A bound for each subset of classes

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $k\ge68$ an integer, and $x\in\mathbb F_p^\times$ such that $y=x^k$ has order at least $n$. Write

~~~math
 A=\left\{\sum_{i=0}^{n-1}b_i y^i:b_i\in\{0,1\}\right\},
 \qquad S=\ln|A|,\qquad
 T=\left\{t_0:t\in(A-A)^k,\ \sum_{j=0}^{k-1}x^jt_j=0\right\}.
~~~

The test asks for $|T|>1$. By [successive division by the multiplier](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one), $|T|=1$ is equivalent to injectivity of the sum on $A^k$. Hence we need only treat $kS\le\ln p$, which we assume throughout.

Use the [all-prime lift](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) at $y$ to obtain a nontorsion unit $\beta$ reducing to $y$. Put

~~~math
 E=\mathbb Q(\beta),\qquad d=[E:\mathbb Q],\qquad H=\ln M(\beta).
 \qquad d\le n/40,\qquad nH+0.38d\le S,\qquad kH<\ln2.                \tag{1}
~~~

Choose a root $\xi$ of $X^k-\beta$ reducing to $x$ as explained below. Put $K=E(\xi)$, $\ell=[K:E]$. For each nonempty subset $J$ of the indices $0,\ldots,k-1$ define

~~~math
 r(J)=\dim_E\mathop{\mathrm{span}}_E\{\xi^j:j\in J\}.
~~~

**Theorem.** There is an absolute constant $C$ such that with $D=C d\ln(2d)$, every $J$ of rank $r<|J|$ gives

~~~math
 \boxed{\displaystyle
                  \ln|T|\ge S-\frac{r}{|J|-r}D.}                      \tag{2}
~~~

For a minimally dependent $J$, there are at least $\exp(S-rD)-1$ distinct signed tuples $t$ with $\sum x^jt_j=0$ and support exactly $J$. They can be chosen to differ from one another at **every** coordinate in $J$. If $0\in J$, this gives the same count of nonzero first-class values using just this support.

For the full set of indices, $r=\ell$. Thus if $X^k-\beta$ is reducible over $E$ then

~~~math
                    \ln |T|\ge S-(k-1)D                               \tag{3}
~~~

simultaneously at **every** $`k`$th root of $y$ in the prime field. For instance, if $4\mid k$ and $\beta=-4v^4$ in $E$, the two factors $X^{k/2}\pm2vX^{k/4}+2v^2$ even give $\ell\le k/2$ at every such root and the loss in (3) is at most $D$. More generally any compatible factor of degree at most $k/q$ for $q>1$ gives a loss of at most $D/(q-1)$.

### Choosing a compatible factor

Extend the reduction $\mathbb Z[\beta]\to\mathbb F_p$ to the ring of integers $\mathcal O_E$ by taking a prime above its kernel and embedding the finite residue field in $`\overline{\mathbb F}_p`$. This uses lying over for an integral extension. The monic irreducible factors of $X^k-\beta$ over $E$ have coefficients in $\mathcal O_E$ since the roots are algebraic integers. Reducing their product shows that at least one reduced factor vanishes at the prescribed $x$. Choose any such factor $F$ and a characteristic-zero root $\xi$ of $F$. Monic division gives $\mathcal O_E[\xi]=\mathcal O_E[X]/(F)$, so the reduction extends by $\xi\mapsto x$. It can again be extended to $\mathcal O_K$ by lying over. Although the residue field can grow, the elements used in the finite sum still reduce into $\mathbb F_p$. No assumption on separability after reduction is needed.

### Counting in the relative span

For each element of $A$ choose one binary representation and evaluate it at $\beta$. The resulting set $U\subset\mathbb Z[\beta]$ maps bijectively onto $A$. Consider

~~~math
                  Z_J=\left\{\sum_{j\in J}\xi^ju_j:u_j\in U\right\}.
~~~

We claim

~~~math
                        \ln|Z_J|\le r(J)(S+D).                        \tag{4}
~~~

The functionals $`z\mapsto\mathop{\mathrm{Tr}}_{K/E}(\xi^a z)`$, $0\le a<\ell$, form a basis of the dual by nondegeneracy of the trace pairing and the power basis. Choose $r(J)$ whose restrictions span the dual of the indicated subspace. Their joint values separate all of $Z_J$.

Each single trace $w$ belongs to $\mathcal O_E$. In an embedding $\sigma$ of $E$ write $\lambda=\sigma\beta$. Every extension of $\sigma$ to $K$ has $|\sigma'\xi|=|\lambda|^{1/k}$. Since $a+j\le 2k-2$, summing the geometric progression gives

~~~math
 |\sigma w|\le k^2 e^{2H}\max(1,|\lambda|)^n
     \begin{cases}
       n,&|\lambda|=1,
       \\ \min(n,1/\big||\lambda|-1\big|),&|\lambda|\ne1 .
     \end{cases}
~~~

Distinct traces differ by at least one in some embedding by the nonzero integral norm. Count boxes of side $1/3$ in the real coordinates and the two coordinates of each complex pair. Let $s$ count conjugates of modulus one, both members of a pair included. By the [product bound on radial distances](the-degree-detected-by-expansion-at-one-stride.md#radial-distances) the log count is at most

~~~math
                       nH+s\ln n+O(d\ln(2d)).                         \tag{5}
~~~

Here $k\ll(\ln(2d))^3$ by (1) and the [degree lower bound for log measure](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length), so the factors $k^2$ fit in the error.

For $n\le C_0d^2$ with $C_0$ a fixed large absolute constant, (5) is at most $S+O(d\ln(2d))$ by (1). For $n>C_0d^2$, distinct binary values at $\beta$ stay distinct on reduction. Indeed, the log absolute norm of a nonzero difference is at most $d\ln n+nH<\ln p$ by (1) and $\ln p>(n-1)\ln2$, taking $C_0$ large enough. Now the [lower estimate (2) at a varying unit](the-degree-detected-by-expansion-at-one-stride.md#counting-at-a-varying-algebraic-unit) gives $S\ge nH+s\ln n-O(d\ln(2d))$. Thus (5) costs at most $S+D$ in either range. Taking all the selected traces proves (4).

### Counting coordinates inside a single fiber

Take a largest fiber of the map $U^J\to Z_J$. By (4) its size is at least

~~~math
                       \exp\big((|J|-r)S-rD\big).                     \tag{6}
~~~

Expose its entries in order of increasing $j$. If $\xi^j$ is outside the $E$-span of the later powers, its coordinate is forced once the earlier ones are fixed. This follows by subtracting two equal sums in $K$ and using $U\subset E$. There are exactly $r$ such indices by the successive rank increments when reading in reverse.

At every other index fix an arbitrary tuple in the fiber with the given prefix. Subtract it from each tuple with that prefix, reduce and divide by $x^j$. All remaining indices now lie between $0$ and $k-1$. Padding by zeros shows that the coordinate difference at $j$ reduces into $T$. Since the reduction of $U$ is bijective onto $A$, there are at most $|T|$ choices for this coordinate. Thus (6) is at most $|T|^{|J|-r}$, as required.

For a minimally dependent $J$, deleting any one index leaves independent powers. Consequently two different tuples in the fiber cannot agree at any entry. Their reductions also differ at every entry. Fix one tuple, subtract it from all others and pad by zeros outside $J$. This proves the exact support assertion using $|J|-r=1$.

### When the dependencies are detected exactly

If

~~~math
                       \ell d\ln(kn)+\ell nH<\ln p,                  \tag{7}
~~~

every independent subset $J$ gives an injective modular sum on $A^J$. Indeed an equality lifts to the difference $P(\xi)$ of two binary words of length $kn$. Here $[K:\mathbb Q]=\ell d$ and $\ln M(\xi)=\ell H/k$ by summing over extensions. Thus (7) bounds the log absolute norm of any nonzero difference strictly below $\ln p$, and a difference reducing to zero must vanish in $K$. Independence then gives equality in each coordinate. A sufficient condition for (7) is $kd\ln(kn)+kS<\ln p$.

If also $S>(k-1)D$, every dependent subset contains a minimal dependence giving a nonzero signed relation. Thus the injective subsets are precisely the independent ones. The direction forcing a collision uses no hypothesis (7).

### Which supports can be prescribed

Fix a complex realization, take a primitive $`k`$th root of unity $\omega$ and let $B$ consist of the residues $b$ for which $\xi\omega^b$ is a root of $F$. Then

~~~math
          r(J)=\mathop{\mathrm{rank}}_{\mathbb C}
                        (\omega^{bj})_{b\in B,\ j\in J}
                   \ \ge\ \ell |J|/k .
~~~

Indeed the $\ell$ embeddings over $E$ give an invertible matrix on the power basis by Vandermonde. Apply these embeddings to the powers indexed by $J$ and divide each column by $\xi^j$. This proves the identity. The resulting submatrix of the Fourier matrix has squared operator norm at most $k$ and sum of squared entries in modulus $\ell|J|$. This proves the inequality. In particular the full set of indices minimizes the loss factor in (2) among dependent subsets.

For prime $k$ we have $r(J)=\min(\ell,|J|)$. To see this, select any square minor of size $v$ with columns $0\le j_1<\cdots<j_v<k$. Divide the polynomial determinant $\det(X_a^{j_b})$ by $\prod_{a<b}(X_b-X_a)$. The quotient is integral by alternation. Its value at all ones is

~~~math
          \det\left(\binom{j_b}{a-1}\right)_{a,b=1}^v
                   =\frac{\prod_{a\lt b}(j_b-j_a)}
                          {\prod_{a=0}^{v-1}a!}.
~~~

The first identity follows by expanding at $X_a=1+u_a$ and taking the lowest possible total degree $v(v-1)/2$. The second follows from the leading coefficients of the binomial polynomials. The value is nonzero modulo $k$. Setting $\omega$ to one modulo $k$ defines a map $\mathbb Z[\omega]\to\mathbb F_k$ since $\Phi_k(1)=k$. The quotient evaluated on the chosen row roots therefore does not vanish. Their Vandermonde is nonzero too, proving the rank assertion. Thus for prime $k$ and $\ell<k$, every prescribed set of $\ell+1$ indices gives at least $\exp(S-\ell D)-1$ signed relations with that exact support and pairwise distinct entries in each of those classes.

## What a failure forces at all shorter powers

There is a second, finite description of the dependence pattern after replacing $x$ by $x^q$ and shortening the words. Suppose $|T|=1$, choose the lift from the [final projection in the all-prime proof](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows), and put $R=S-nH$. For any integer $1\le q\le k$ write

~~~math
 g=\gcd(q,k),\qquad m=\lfloor n/q\rfloor,\qquad
 A_q=\left\{\sum_{i=0}^{m-1} b_i y^{qi}:b_i\in\{0,1\}\right\}.
~~~

Assume $\mathbb Q(\beta^q)=E$. On any set $J$ of indices from $0$ through $k-1$, consider

~~~math
                   (u_j)_{j\in J}\longmapsto
                       \sum_{j\in J} x^{qj}u_j,\qquad u_j\in A_q .
~~~

If the indices are distinct modulo $k/g$, the map is injective. For **each pair** $a<b$ equal modulo $k/g$, put

~~~math
       T_{a,b}=\{u-u':u,u',v,v'\in A_q,
                         \ u+x^{q(b-a)}v=u'+x^{q(b-a)}v'\}.
~~~

Then

~~~math
         \boxed{\displaystyle
          \ln |T_{a,b}|\ge
               \tfrac12 S-\left(\tfrac32+\tfrac1{19}\right)R
                          -\tfrac32\ln2 .}                            \tag{8}
~~~

Whenever the right side is positive, this classifies all the injective subsets at this power. In particular, if no quotient of distinct conjugates of $\beta$ is a root of unity and $R=o(S)$ along a sequence with $S\to\infty$, then simultaneously for all $1\le q\le k$ the shortened first-class test has a nonzero answer exactly when $\gcd(q,k)>1$. Indeed all powers retain degree $d$, and for $g>1$ one can use the pair $0,k/g$.

To prove injectivity write $qj=kh_j+r_j$ with $0\le r_j<k$. Then $0\le h_j<q$, so $y^{h_j}A_q\subseteq A$ since $h_j+q(m-1)<n$. Distinct residues $r_j$ allow the original injectivity on $A^k$ to be applied directly. For a repeated residue, $x^{q(b-a)}=y^c$ for an integer $0<c<q$. The two masks are disjoint and $A_q+y^c A_q\subseteq A$. In a largest fiber the first entry distinguishes all pairs. Subtraction from one reference pair gives

~~~math
                         \ln|T_{a,b}|\ge 2\ln|A_q|-S.                 \tag{9}
~~~

For a uniform lower bound on $|A_q|$, the projection proof of [estimate (5)](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) bounds the logarithm of the number of different remainders in **each** modular fiber by $\epsilon_s\le f/100$. That proof also gives $R\ge0.38 f$. Restricting to the mask of multiples of $q$ only decreases each fiber, and evaluation at $\beta$ factors through the remainder. Thus $\ln|A_q|$ is at least the log binary count at $\beta^q$ of length $m$, minus $R/38$.

The log measure of $\beta^q$ is $qH<\ln2$ by the field assumption. Its log binary count is at least $mI(qH)$ by the [triangular Gaussian collision estimate](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) and Cauchy–Schwarz when $m\ge d$. When $m<d$ all $2^m$ readings are distinct. We use the elementary bound

~~~math
 I(h)=\ln\frac{\sum_{j\in\mathbb Z}e^{-j^2}}
                   {\sum_{j\in\mathbb Z}e^{-e^{2h}j^2}}
                  \ \ge\ \tfrac34 h
                      \qquad (0\le h\le\ln2).
~~~

Indeed by Poisson summation $I(h)=h+\ln L(0)-\ln L(h)$, with $L(h)=\sum_j\exp(-\pi^2e^{-2h}j^2)$. Give $j$ the probability proportional to this summand and put $X=\pi^2e^{-2h}j^2$. Then

~~~math
 (\ln L)''=4(\mathop{\mathrm{Var}}(X)-\mathbb E X),\qquad
 \mathop{\mathrm{Var}}(X)\ge\frac{\mathbb E X^2}{L(h)}
                       \ge\frac{\pi^2}{4L(h)}\mathbb E X .
~~~

The first inequality is Cauchy–Schwarz on $j\ne0$, and $L(h)\le1+2/(e^{\pi^2/4}-1)<2$. Thus $I$ is concave. It vanishes at zero and $I(\ln2)\ge\ln(\sqrt\pi/(1+2/(e^4-1)))>\tfrac34\ln2$. This proves the bound. Consequently $\ln|A_q|\ge \tfrac34(nH-\ln2)-R/38$ by $mq>n-q$. Substitution into (9) proves (8).

These restrictions leave a specific obstacle. A unit of least positive log measure under a degree bound already makes $X^k-\beta$ irreducible, by the [product of roots argument](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#building-a-failure-at-every-large-bit-length). For such units at primes satisfying (7), a proof forcing the original first-class collision would have to exclude the small-measure input itself.
