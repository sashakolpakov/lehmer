# What positive agreements at successive squares force

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ a nonzero residue of order greater than $2n^2$. For two independent fair binary words of width $n$ let $G$ be their signed difference. Put $x_j=x^{2^j}$ and write
```math
 q_{p,k}(x)=\Pr\big[G(x_j)=0\ \text{for all }0\le j\lt k\big],\qquad
 r_{p,k}(x)=\Pr\big[G(x_j)=0,\ G(-x_j)\ne0\ \text{for all }0\le j\lt k\big].
```
For **every** such $x$ and $k\ge1$, the ordinary support $S_n(x)$ satisfies
```math
             q_{p,k}(x)\,|S_n(x)|^{2^k-1}\ge1.                       \tag{1}
```
Indeed Cauchy–Schwarz bounds the joint collision probability below by the reciprocal of the joint support size. The latter is at most the product of the supports at the $x_j$. A word at $x_j$ uses every $`2^j`$th position at $x$ and fits in $2^j$ consecutive blocks of width $n$, giving $|S_n(x_j)|\le |S_n(x)|^{2^j}$.

Lehmer's conjecture is equivalent to the existence of a fixed $k$ such that $q_{p,k}(x)\le p^{-1/4}$ for every eligible $x$ outside a set of primes of relative density zero. In particular (1) converts that joint estimate directly to the ordinary exponent $1/(4(2^k-1))$. The analogous bound for $r_{p,k}$ at the same $x$ can lose every positive collision even at small ordinary supports. The examples below realize this at every level and quantify the loss. [Estimates with the negative readings retained](counting-one-binary-collision-through-successive-squarings.md)

## Distinct factors even through field-degree drops

Suppose every nontorsion unit has log Mahler measure at least $h_0>0$. Fix $k$ with $kh_0\ge\ln2$. For $N=\lceil\log_2(2X)\rceil$ the number of primes in $[X,2X]$ with a violating mark is $O(2^k X^{1/2}\ln(2N))$.

Use the resultant exception $E_p(G,H)$ from the joint-collision estimate. It records that $p$ divides some nonzero resultant of an irreducible nonmonomial factor of $G$ with $H(T^{2^j})$, $0\le j<k$. For independent differences $G,H$ let $s_p=\Pr[E_p(G,G)]$ and $c_p=\Pr[E_p(G,H)]$. Averaging the logarithmic resultant bound over the words gives $\sum_{X\le p\le2X}(s_p+c_p)\ll2^k\ln(2N)$, uniformly before selecting the mark. [Resultant count on a dyadic interval](counting-one-binary-collision-through-successive-squarings.md#counting-the-primes-where-word-relations-fail-to-lift)

Take a nonzero $G$ agreeing at all the positive readings and outside $E_p(G,G)$. An irreducible factor marked at $x$ supplies a nontorsion algebraic unit $\alpha$. Indeed the order bound excludes all cyclotomic factors of degree below $n$. For every $j<k$ its powered minimal polynomial $P_j$, that of $\alpha^{2^j}$, divides $G$ by the resultant test. These $k$ irreducibles are distinct because their roots have strictly increasing absolute logarithmic Weil heights $2^j h(\alpha)$. Their degrees may decrease. Consequently
```math
        D=\prod_{j=0}^{k-1}P_j\mid G,\qquad
                      \ln M(D)=\sum_{j=0}^{k-1}\ln M(P_j)\ge k h_0.  \tag{2}
```
For a second positive collision $H$ outside $E_p(G,H)$, the same $D$ divides $H$. For any fixed such $D$ the binary fiber estimate gives $\Pr[D\mid H]\le\exp[-n I(\ln M(D))]$, with $`I(t)=v\,\mathrm{arctanh}(v)-t`$, $v=\sqrt{1-e^{-2t}}$. This follows by conditioning on the first of the two words making up $H$. Since $I(\ln2)\ge3/8$, this probability is at most $b=e^{-3n/8}$. [Fiber bound for a reducible unit polynomial](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Writing $q=q_{p,k}(x)$, averaging over the first collision gives
```math
              c_p\ge (q-2^{-n}-s_p)_+\,(q-b)_+ .
```
Here $2^{-n}$ accounts for the identical words $G=0$. Thus at a violating mark and sufficiently large $p$, either $s_p\ge p^{-1/4}/4$ or $c_p\ge p^{-1/2}/4$. Summing the two bounds proves the stated exception count. The examples in the next section prove the converse without an assumption about sign-distinguishing witnesses.

## A small ordinary support with every negative agreement forced

Start with any nontorsion algebraic unit of Mahler measure below two. In its field take a unit $\delta$ whose class generates the primitive lattice on the same rational line in the free unit group modulo torsion, choosing its sign of exponent so that the starting unit is a positive power times a root of unity. Put $H=\ln M(\delta)$. The Weil height cannot increase in this operation and the degree is at most the original degree. Thus $H$ is no larger than the starting log measure. Primitivity excludes membership in the squares times roots of unity. In particular $\delta$ is neither a square nor of the form $-4t^4$. The binomial irreducibility criterion gives irreducibility of $T^{2^k}-\delta$ over the original field, hence over $\mathbb Q(\delta)$, for every $k$. [Primitive source and binomial criterion](how-many-neighboring-root-indices-can-separate-the-two-dilates-at-one-prime.md#an-interval-of-indices-for-one-seed)

Fix $k$ and take a $`2^k`$th root $\gamma$ of $\delta$. At $0\le j<k$, the two numbers $\gamma_j=\gamma^{2^j}$ and $-\gamma_j$ are conjugate over $\mathbb Q(\delta)$ by binomial irreducibility. The degree of $\gamma_j$ is $2^{k-j}\deg\delta$, and the height formula gives $\ln M(\gamma_j)=H$ at every level. At any degree-one reduction $x$ of $\gamma$ and every sufficiently large $p$, uniformly in the words of width $n$,
```math
 G(x_j)=0
 \quad\Longleftrightarrow\quad G(\gamma_j)=0
 \quad\Longleftrightarrow\quad G(-\gamma_j)=0
 \quad\Longleftrightarrow\quad G(-x_j)=0 .                              \tag{3}
```
Indeed the integer norm of a nonzero value at either sign has modulus at most $n^{\deg\gamma_j}e^{(n-1)H}<p$ since $H<\ln2$ and the source is fixed. Completely split primes in a fixed normal closure give a positive proportion on each sufficiently large dyadic interval, even after excluding low-order reductions. Such an exclusion costs at most $O_\gamma(N^4)$ primes, by taking the product of norms of $\gamma^i-1$ for $1\le i\le2N^2$. [Split primes and the order exclusion](counting-one-binary-collision-through-successive-squarings.md#split-reductions-in-the-absence-of-a-gap)

Counting the embedding-lattice points in the endpoint box for each $\gamma_j$ bounds its width-$`n`$ support by $\exp(nH+O_{\gamma,k}(\ln(2n)))$. The coordinate bound at an embedding $\sigma$ is $n\max(1,|\sigma\gamma_j|)^{n-1}$, with complex places counted twice in the volume. The reduction of the ordinary support therefore satisfies $|S_n(x)|\le p^{H/\ln2+o(1)}$. Cauchy–Schwarz gives a joint positive collision probability at least the reciprocal of the product of the $k$ individual support bounds. Conversely the $k$ distinct positive minimal polynomials have product of log measure exactly $kH$. Equivalence (3) and the native fiber bound give
```math
      e^{-nkH-O_{\gamma,k}(\ln(2n))}
              \le q_{p,k}(x)\le e^{-nI(kH)},\qquad r_{p,k}(x)=0.     \tag{4}
```
Starting with Lehmer's degree-ten unit gives an unconditional example at an ordinary exponent at most $\log_2(1.1762808\ldots)<0.235$ for every fixed depth. [The degree-ten source](when-a-short-binary-collision-forces-coverage-at-a-power.md#using-parity-alone-at-consecutive-squarings)

Under failure of Lehmer's conjecture one can take $H$ arbitrarily small for any fixed $k$. Choosing $kH<(\ln2)/4$ violates the positive-agreement bound on a positive proportion of dyadic primes. More quantitatively $t-t^2\le I(t)\le t$ for small $t>0$, so the positive collision rate in (4) is $kH+O((kH)^2)+o(1)$, with the limit in $p$ taken first. Linear growth in the number of positive readings is attainable to first order. At these same primes all ordinary collisions at every level already agree at its negative reading.

## Other positive integer powers

Let $A$ be any fixed finite set of distinct positive integers and require the two words to agree at $x^a$ for all $a\in A$. Denote its probability by $q_{p,A}(x)$. The block argument for (1) gives
```math
          q_{p,A}(x)\, |S_n(x)|^{\sum_{a\in A}a}\ge1 .
```
If $1\in A$, the same upper proof selects a factor of $G$ at $x$ and uses $H(T^a)$ in each resultant. The total dyadic exception count is $O(X^{1/2}(\sum_{a\in A}a)\ln(2N))$ whenever $|A|h_0\ge\ln2$. Indeed the powered heights $a h(\alpha)$ are pairwise distinct, and the logarithmic resultant sum for one pair of words is at most $n\ln(n)(|A|+(\sum_{a\in A}a)/2)$ before dividing by $\ln X$. The consecutive list $`A=\{1,\ldots,k\}`$ therefore gives the ordinary exponent $1/(2k(k+1))$ at $kh_0\ge\ln2$.

For any such list, even without $1\in A$, the example works with $B=2\mathop{\mathrm{lcm}}(A)$ and $\gamma^B=\delta$. Primitivity of $\delta$ modulo torsion excludes every prime power obstruction in the binomial criterion, so $T^B-\delta$ is irreducible. At each $a\in A$, the power $\gamma^a$ has even relative degree $B/a$, its negative is conjugate to it, and its log measure is $H$. Consequently (3) and (4) hold for these marks with $k=|A|$. The first-order linear rate thus occurs for arbitrary spacings of the positive exponents.
