# Progression sections at an unsplit failure of the augmented sumset test

Fix $k\ge2$. At a prime $p$ write $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, $m=\lfloor a/k\rfloor$ and let $x$ be a nonzero scalar of order at least $\lceil\log_2p\rceil$. For $m\ge1$ let $B$ be the binary subset sums on the powers $1,x^k,\ldots,x^{k(m-1)}$ and put $S=B+xB$. The augmented test accepts when $|B|=2^m$ or $|S|^4>|B|^5$. The following restrictions on the inputs still suffice for a uniform positive fraction in the weighted selection problem. In particular they apply at the first open augmented stride $k=5$. [Augmented test and degree-ten example](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md#accepting-a-completely-dissociated-residue-class)

For a progression $P$ inside $`\{0,\ldots,m-1\}`$ of length $b$ and positive step $g$, write $B_P$ for the subset sums on $x^{ki}$ with $i\in P$. A singleton may have any step. Fix an integer $J\ge2$ and $0<\epsilon<1$. It suffices to establish the augmented test just for inputs satisfying **all** of the following conditions.

* For every such progression, simultaneously,
  ```math
         \ln|B_P|\ \ge\ (1-\epsilon)\min(g,J)\frac{b}{m}\ln|B|.          \tag{1}
  ```
* The gcd of the index spacings in minimal signed zero subwords is one both for the denominator in its own row indices $i$ and for the two classes together in their original exponent indices $ki,ki+1$. A minimal zero subword has no nonempty proper zero subword with the original signs.
* The prime can be restricted to a set of relative density one, and one need only test multipliers of odd squarefree order exceeding $\sqrt p$ there, for all sufficiently large primes.

Passing the test on these inputs at a specified $k$ forces every nontorsion algebraic unit to have logarithmic Mahler measure greater than $\min(\ln(7/5),\epsilon/(4J))/k$. If one omits (1) and retains the two gcd conditions, the bound is $\ln(7/5)/k$. Conversely a uniform positive selection fraction makes the original raw test pass for every sufficiently large fixed $k$, hence also on the stated restricted inputs. Thus the existence of a working $k$ on the restricted class is equivalent to the uniform fraction. Passing at a specified $k$, including five, remains open. [Selection fraction from a measure bound and converse](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#keeping-just-two-of-the-residue-classes)

## Simultaneous bounds at one source

Suppose a nontorsion unit has logarithmic measure $H$ with $0<s=kH\le s_0=\ln(7/5)$. Taking the norm over a class of conjugates with torsion ratios gives a unit $\alpha$ of the same measure for which every positive power generates the same number field. Put $\beta=\alpha^k$, so $\ln M(\beta^g)=gs$ for every positive integer $g$. First form $B$, $S$ and the sections at $x=\alpha$ in this field. Each progression contributes a nonzero scalar multiple of $\Sigma_b(\beta^g)$. The binary entropy lower bound gives
```math
      \ln|B_P|\ge b I(gs),\qquad
      I(v)=\sum_{j\ge1}\frac{(1-e^{-2v})^j}{2j(2j-1)}.
```
The embedding lattice upper bound on the first $km$ powers of $\alpha$ gives $\ln|S|\le sm+O_{\alpha,k}(\ln(2m))$. It bounds $\ln|B|$ as well. For this fixed source, both upper bounds are at most $(1+1/4000)sm$ for every sufficiently large $m$. [Power normalization and embedding bound](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion) · [Finite binary entropy inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The function $I$ is increasing and concave with $I(0)=0$. Two explicit bounds on the whole interval $0<s\le s_0$ are
```math
             5I(s)>(4+3/1000)s,\qquad I(2s)>(109/100)s.                    \tag{2}
```
For the first use concavity and check the endpoint. The first four terms there satisfy the rational inequality
```math
      5\sum_{j=1}^4\frac{(24/49)^j}{2j(2j-1)}
        >(4+3/1000)\,(337/1000),\qquad s_0<337/1000.
```
For the second use the concave first term $(1-e^{-4s})/2$, whose value at $s_0$ is $888/2401>(109/100)(337/1000)$. The logarithmic bound follows by summing the exponential series through degree four at $337/1000$. Thus for every sufficiently large width the same source satisfies
```math
        |B|<2^m,\qquad \frac{|B|^5}{|S|^4}>e^{sm/500}.                      \tag{3}
```
Indeed $\ln|B|\ge m I(s)$ and the stated upper bound on $\ln|S|$ costs at most $sm/1000$ beyond $4sm$ after multiplication by four. [Concavity of the entropy bound](a-five-fourths-sumset-test-on-a-squaring-cycle.md#numerical-constants-and-a-test-that-passes-at-the-original-multiplier)

If also $s\le\epsilon/(4J)$, then $I(v)\ge(1-e^{-2v})/2\ge v-v^2$. With $u=\min(g,J)$ this gives $I(gs)\ge us(1-\epsilon/4)$. At every sufficiently large width $\ln|B|/m\le (1+\epsilon/4)s$, which proves (1) at every section simultaneously. These estimates depend on the width through the one bound for $B$ alone.

## What an arithmetic progression partition loses

Partition the denominator positions into progressions $P_h$ of lengths $b_h$ and possibly different steps $g_h\ge2$. For every sufficiently large width, simultaneously for every such partition, addition from the product of section supports to $B$ has mean fiber size
```math
      \frac{\prod_h |B_{P_h}|}{|B|}
          \ \ge\ \exp\!\left(\sum_h b_h I(g_hs)-\ln|B|\right)
          \ >\ e^{sm/12}.                                                     \tag{4}
```
The last bound uses (2) and $109/100-(1+1/4000)>1/12$. When (1) holds, the same mean is also at least $|B|^{(1-\epsilon)\sum_h b_h\min(g_h,J)/m-1}$. In particular the two residue classes modulo two together have product at least $|B|^{2(1-\epsilon)}$.

If $t$ positions are deleted, the product of the section cardinalities decreases by a factor of at most $2^t$, while the combined support stays inside $B$. Consequently more than $sm/(12\ln 2)$ positions must be removed to make the surviving subtotals independent for any one of these partitions. This assertion allows arbitrary choices of the deleted positions after the partition has been specified.

There is also a probability bound when the choice of partition or deletion depends on the observed total. Choose all $m$ binary digits independently and uniformly. Given their sum $y$, choose a partition as above, delete at most $t$ positions, and list at most $K$ possible tuples of the surviving section sums. The chance that the list contains the actual tuple is less than $K2^t e^{-sm/12}$. Indeed the binary entropy estimate bounds **each** atom of a section by $e^{-b_h I(g_hs)}$. For any fixed choice of partition its full section sums are independent random variables, since they use disjoint digits. Fix a possible total $y$ and its chosen partition, deletions and list. Filling the deleted digits gives at most $K2^t$ possible full tuples, each of probability at most $e^{-m I(2s)}$ before observing the total. Sum this bound over the at most $|B|$ values of $y$ and apply (2). The bound also applies to randomized choices by conditioning on their independent random seed. [Maximum binary atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Apply (4) to the partition by any stride $g\ge2$, including strides greater than $m$. The strict inequality forbids independent subtotals. The denominator has a signed collision by (3). If a prime divided every spacing in its minimal zero subwords, then every zero subword would decompose into minimal ones, each in a single residue modulo that prime. Every equality of two sums would therefore determine equal subtotals in every residue, contradicting (4). The row-index spacing gcd is one. In the two-class mask these same minimal subwords still occur, and their spacings have gcd $k$. By (3), addition $B\times\alpha B\to S$ is noninjective. A signed witness with different subtotals must contain a minimal zero subword meeting both classes. Its mixed spacing is congruent to $1$ or $-1$ modulo $k$. This forces the spacing gcd on the pair to be one as well.

## The same prime and the same multiplier

On a positive proportion of primes in every sufficiently large dyadic interval, $\alpha$ has a scalar reduction $x$ of odd squarefree order above $\sqrt p$. At each such reduction and the prescribed width $a$, every binary equality agrees with its native equality. Indeed a signed difference polynomial $Q$ of degree below $a$ has nonzero norm at $\alpha$ of absolute value at most $a^{\deg\alpha}e^{aH}<p$ whenever $Q(\alpha)\ne0$. Conversely, native zeros reduce to zeros. Every section in (1), every partition in (4), every deletion, and the whole two-class union lie within this one prefix. Their support sizes and their minimal signed subwords therefore transfer at the same $x$. A density-zero set cannot contain a fixed positive proportion in a sequence of dyadic intervals tending to infinity. This proves the restricted criterion with the stated quantifiers. [Positive-proportion high-order scalar reductions](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md) · [Binary partition transfer](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)
