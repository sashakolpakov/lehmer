# Additive and multiplicative Sidon conditions on long power windows

For a prime $p$ and $x\in\mathbb F_p^\times$ of order at least $n=\lceil\log_2 p\rceil$, let $Y_n(x)$ count ordinary binary subset sums of the first $n$ powers, and put $g=(\log Y_n(x))/n$. Call a list additive $B_h$ when its sums of $h$ entries determine their index multiset, allowing repetitions. Multiplicative $B_h$ uses products of nonzero entries. Sidon's condition is $B_2$.

Fix **any** integer $h\ge2$ and constant $L\ge1$. To prove the uniform positive lower bound for $g$, it suffices to prove it on a density-one set of primes for multipliers satisfying all of the following conditions, simultaneously:

* The order exceeds $L\sqrt p$.
* For every $2\le j\le h$, the first $\lfloor Lp^{1/(2j)}\rfloor$ powers are additive $B_j$.
* For every $2\le j\le h$, the numbers $1-x^i$ with $1\le i\le\lfloor Lp^{1/(2j+1)}\rfloor$ are multiplicative $B_j$. For $j=2,3$ we may include *both signs* of the exponent $i$.

For example one may require additive Sidon through $Lp^{1/4}$ powers, unique triple sums through $Lp^{1/6}$, multiplicative Sidon for the translated signed powers through $Lp^{1/5}$ and unique triple products through $Lp^{1/7}$. In every case the binary subset sums to be bounded still use the original logarithmic window. A proof of exponential growth for inputs satisfying these simultaneous hypotheses is open. [The signed Sidon reduction on its own, without selecting a new native source](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#a-sufficient-restriction-on-a-power-of-the-prime)

## What an unrestricted failure would supply

Here is a version in which the number of tests grows as the observed rate tends to zero. Write $v=\log(1/g)$ and, for $v$ sufficiently large, put

~~~math
        K=\left\lfloor c(v/\log v)^{1/5}\right\rfloor,\qquad
        T_s=\left\lfloor(p/\sqrt g)^{1/s}\right\rfloor ,
~~~

with an absolute constant $c>0$ chosen sufficiently small. If the unrestricted bound fails, there are arbitrarily small rates, on a positive proportion of primes in each sufficiently large dyadic interval for each prescribed upper rate, with these two properties at the same $x$:

1. For every $2\le s\le K$, a nonzero integer polynomial supported on exactly $s$ sites, with coefficient magnitudes at most $K$ and exponent span at most $T_s$, is nonzero at $x$. An overall monomial can be removed. In particular all $2j$-site tests and the tests on fewer sites certify the additive $B_j$ property through $T_{2j}$ positions for $2j\le K$.
2. For $2\le j\le\lfloor\log_2 K\rfloor-1$, an equality between products of $j$ numbers $1-x^i$, $0<|i|\le T_{2j+1}$, holds exactly when the corresponding two Laurent polynomials in an indeterminate are identical. In particular positive exponents give a multiplicative $B_j$ list.

The proportions and the onset in prime size can depend on the prescribed upper rate. These necessary features of a failure yield the sufficiency statement: take the upper rate small enough that $K\ge2^{h+1}$ and $g^{-1/(2(2h+1))}>2L$. The two-site test excludes order at most $T_2$. An intersection with any density-one set of primes preserves a positive lower proportion in each sufficiently large dyad.

## Selecting the source before the prime

Failure at the original width gives nontorsion units of arbitrarily small positive log Mahler measure by the all-prime inverse bound. For such a failure the sparse-relation avoidance theorem produces power-stable units $\beta$ with $H=\log M(\beta)\to0$ for which no nonzero Laurent polynomial with at most $`K_*`$ terms and coefficient magnitudes at most $`K_*`$ vanishes at $\beta$, at **any** span. Here one can take

~~~math
    K_*=\left\lfloor c_*(V/\log V)^{1/5}\right\rfloor,
               \qquad V=\log(1/H),
~~~

for an absolute $`c_*>0`$. In the construction the initial measure is replaced by a measure between its square root and twice that square root. This only changes the absolute constant in terms of the final $H$. The proof counts normalized minimal signed relations by the uniform theorem on nondegenerate solutions to unit equations, then takes a power avoiding the gcds of their exponent differences. [Inverse bound for the cyclic word](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Source selection with growing arity and coefficient budget](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#choosing-powers-that-avoid-every-sparse-relation)

Fix this $\beta$ before the prime dyad. Write $d=\deg\beta$. At every scalar reduction $x$ modulo sufficiently large $p$, every binary collision at width $n$ lifts. Indeed a signed word $W$ of width $n$ has absolute norm at most $n^d e^{(n-1)H}<p$ since $H<\log2$ and $d$ is fixed. A congruence $W(x)=0$ would force divisibility by $p$ if that norm were nonzero. The native finite-width atom bound and the embedding-box upper bound now give

~~~math
             (1-e^{-2H})/2\le g\le H+O_\beta(\log(2n)/n).
~~~

In particular $H/2\le g\le2H$ at all sufficiently large scalar reductions of each of the chosen sources. With $c$ sufficiently small, $`K\le K_*`$ there. [Native finite-width lower bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Embedding-box upper bound](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#why-the-test-contains-witnesses-of-a-failure)

## Paying for every polynomial window in the same dyad

For $X<p\le2X$ put $U_s=\lfloor(3X/\sqrt H)^{1/s}\rfloor$, so $T_s\le U_s$. Count scalar prime–root pairs with weight $\log p$. The prime ideal theorem in $\mathbb Q(\beta)$ gives total weight $(1+o_\beta(1))X$. Finitely many primes dividing the order index or the field discriminant have no effect, and prime ideals of residue degree at least two contribute $O_d(\sqrt X\log X)$ in this range. For any integer polynomial $F$ with $F(\beta)\ne0$, the total weight of pairs at which $F(x)=0$ is at most $\log |N F(\beta)|$. Each distinct scalar root at a prime supplies a distinct degree-one prime ideal dividing $F(\beta)$. If $F$ has span $u$ and coefficient one-norm $B$, this log norm is at most $d\log B+uH$ after removing a monomial. [Prime ideal theorem and weighted count of scalar roots](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#a-sufficient-restriction-on-a-power-of-the-prime)

Normalize the least exponent of each $s$-site additive test to zero. There are at most $`(2K_*)^s U_s^{s-1}`$ coefficient and exponent choices. Their native values are nonzero, by source selection. For each $`s\le K_*`$ the total excluded weight is at most

~~~math
          (2K_*)^s U_s^{s-1}\big(d\log(sK_*)+U_sH\big).
~~~

For fixed $\beta$ the term with $d$ is $o_\beta(X)$ even after summing over $s$. The remaining fraction of $X$ is at most $`3\sqrt H\sum_{s=2}^{K_*}(2K_*)^s=H^{1/2-o(1)}`$ as the sources tend to measure one, because $`K_*\log(2K_*)=o(V)`$. This proves the first required property outside that fraction.

For the $j$-fold products the two exponent multisets give at most $(2U_{2j+1})^{2j}$ choices of ordered signed indices. Subtract the two products as Laurent polynomials. A nonzero difference has coefficient cost at most $`2^{j+1}\le K_*`$, so it is nonzero at $\beta$. Its span is at most $2jU_{2j+1}$. Thus the total excluded weight for that $j$ is at most

~~~math
      (2U_{2j+1})^{2j}\big(d(j+1)\log2+2jU_{2j+1}H\big).
~~~

The $d$ terms again total $o_\beta(X)$. The rest divided by $X$ is at most $`3\sqrt H\sum_{j\le\log_2 K_*}2j\,4^j=H^{1/2-o(1)}`$. At small enough fixed $H$ all additive and multiplicative exclusions together therefore leave at least $X/2$ weighted scalar pairs in every sufficiently large dyad. There are at most $d$ roots at any prime, yielding the required positive proportion of primes. The order test from $s=2$ and $1-X^a$ also ensures that every translated power used in a product is nonzero.

## Which signed product identities survive

For positive indices the factors $1-X^j$ determine their exponent multiset. Remove common factors on both sides: the least remaining exponent contributes a first nonconstant coefficient equal to minus its multiplicity. For signed indices write each product as

~~~math
 (-1)^b X^{-u}\prod_{a}(1-X^{|a|}),
 \qquad b=\#\{a<0\},\quad u=\sum_{a<0}|a|.
~~~

It follows that the exact tests for a formal identity are equality of absolute-exponent multisets, equality of $u$, and equality of the parity of $b$. With at most three factors these conditions already force equality of signed multisets. For equal negative counts of one or two, the negative singleton or the complementary positive singleton is determined by its sum. Counts differing by two cannot give the same sum on at most three positive entries: zero is less than the sum of two, and one entry is less than the sum of all three. Thus both signs are admitted in the multiplicative $B_2$ and $B_3$ conclusions. With four or more factors the formal-identity rule retains the exact exceptions.

For a finite example take $p=100003$, $x=3$, $L=1$, $h=3$. At additive arities two and three the windows have lengths 17 and 6, giving all 153 pair sums and all 56 triple sums. On the signed translated windows through exponents of magnitudes 10 and 5 the 20 and 10 entries give all 210 pair products and all 220 triple products. These counts follow by enumerating unordered index multisets with repetition. Direct enumeration of all binary subsets at the original width $n=17$ gives $Y_n(3)=74754$. The order exceeds the square root of the prime, as is seen by testing all positive powers through 316.
