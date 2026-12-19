# The number of signed values on every selection of classes at the cutoff

The [array of roots near the minimum](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#an-array-in-a-single-cyclic-group) has a transition from no witness to a positive count. We calculate the log count through the transition, including the potentially ambiguous integer. The formula works simultaneously on **every selection of the residue classes**. At a divisor the entire transition for a single coordinate takes just one unit of stride.

## A formula using only finite counts

Let $2^j\le n<2^{j+1}$, put $L=\exp(j/(\ln j)^2)$, and let $`S_*`$ be the minimum log count of binary sums on $1,y,\ldots,y^{n-1}$ over all $n$-bit primes and multipliers of order at least $n$. At an individual prime $p$ let $S_n(z)$ be the analogous log count at $z$.

For $x^r=y$ and $q\ge2$, choose coefficients $`u_i\in\{-1,0,1\}`$ on the $qn$ sites and put

~~~math
               z_a=\sum_{i=0}^{n-1}u_{qi+a}x^{qi+a}
                                      \quad(0\le a\lt q).
~~~

Given $`J\subseteq\{0,\ldots,q-1\}`$ count the tuples

~~~math
            T_{q,J}(x)=\left\{(z_a)_{a\in J}:
                                    \sum_{a=0}^{q-1}z_a=0\right\}.
~~~

The unselected coordinates are free. Write $`T_q(x)=T_{q,\{0\}}(x)`$. Put

~~~math
     S=S_n(y),\qquad \lambda=\frac{\ln p}{S},
       \qquad g=\gcd(q,r),\qquad b=q/g .
~~~

The $q$ indices form $g$ blocks of size $b$ by taking residues modulo $g$. Write $m(J)$ for the number of blocks **entirely contained** in $J$.

**Theorem.** Assume uniform exponential growth of the ordinary binary sums fails. On a set of indices $j$ of natural density one, for **every** bit length $n$ in the indicated range there are $2^{n-o(n)}$ primes of $n$ bits with the following property. At each prime there is a $y$ of order greater than $p^{1/3}$ coprime to every positive integer through $L$, with $`S=(1+o(1))S_*`$ and $S/n\to0$. For all $1\le r\le L$, all $x^r=y$, all $2\le q\le L$ and all $J$ simultaneously, if $bS\le n/100$,

~~~math
 \boxed{\displaystyle
   \ln|T_{q,J}(x)|
      = S\left[b(|J|-m(J))+
             \min\{b\,m(J),(q-\lambda)_+\}\right]
                       +o(S/L^A) .}                                  \tag{1}
~~~

Here $u_+=\max(u,0)$ and one may take any fixed $A>0$ on the same family. The estimate still holds with signed coefficients of magnitude at most any integer through $\lfloor e^L\rfloor$. The condition on $b$ is automatic at divisors $q\mid r$ for large $j$. In particular there,

~~~math
      \boxed{\displaystyle
           \ln|T_{q,J}(x)|
               =\min\{|J|S,(qS-\ln p)_+\}+o(S/L^A).}                 \tag{2}
~~~

For a single coordinate the main term is zero through $\lambda$, grows linearly to $S$ at $\lambda+1$, and equals $S$ thereafter. The estimate within its error does not decide exact vanishing. For a nondivisor with $bS\le n/100$, a single coordinate gives $bS+o(S/L^A)$ since no block fits in one coordinate.

In the complementary range $bS>n/100$ we have

~~~math
               \ln|T_q(x)|\ge(1-o(1))S_n(x^q)\ge n/200                \tag{3}
~~~

for large $j$, already for signed digits of magnitude at most one. Thus the entire one-coordinate distinction between divisors and nondivisors can also be made by a size test. Through $q\le\lambda$ all divisors give log count $o(S/L^A)$ and all nondivisors give at least $(2-o(1))S$.

## The prime family and the available errors

Use the [construction of the near-minimum](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length) with

~~~math
      a_j=\lceil j/(\ln j)^{3/2}\rceil,\quad
      D=2^{j-a_j},\quad W=2^{a_j/4},\quad M=\lfloor e^L\rfloor .
~~~

The proof there works uniformly over the present dyadic block. Indeed in the averaging argument for the minimum positive log measures $h_D$ use $\ln(h_{2^{j-a_j}}/h_{2^{j+1}})$, adding only one step to the length of each sum. This gives $h_D=(1+o(1))h_n$ throughout each retained block. All later estimates use $D\le n/W^4$ and $\ln n\asymp j$, so apply to each such $n$.

Write $\beta$ for the chosen unit, $E=\mathbb Q(\beta)$, $d=\deg\beta\le D$, and $H=\ln M(\beta)=h_D$, where $M(\cdot)$ denotes Mahler measure. In particular $H\gg j^{-3}$. Each $X^r-\beta$ is irreducible over $E$. Fix any $\xi^r=\beta$. Every reduction of $\beta$ in the construction extends by $\xi\mapsto x$ for any $x^r=y$. We use the formulas

~~~math
        [\mathbb Q(\xi):\mathbb Q]=rd,\quad
        \ln M(\xi)=H,\quad \ln M(\xi^q)=bH,\qquad
                     nH\le S\le nH+O(d\ln n).                         \tag{4}
~~~

They follow from (5) and (9) of that construction, including its lower bound on binary sums.

We need the size of the prime family a little more precisely. In the [prime count](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) the logarithm of the parameter in (7) there is $O(d L^C(\ln n+L^C))$ for some absolute $C$, hence $o(n/W^3)$ since every fixed power of $L$ is $o(W)$. Thus the loss in the log count from the exceptional zero is $o(n/W^3)$ by Theorem 3.3 cited there. Division by the extension degree, the logarithm of the endpoint, and the base field degree together cost $O(L^C+\ln n)$ in the log count. Removing higher-degree ideals and the primes of small order still leaves a set $\mathcal P$ of rational primes with

~~~math
                 \ln|\mathcal P|\ge n\ln2-o(n/W^3).                   \tag{5}
~~~

At each prime fix the chosen reduction of $\beta$. We write $O(n/W)$ for errors that are $o(S/L^A)$ for every fixed $A$ by (4).

## Retaining the smaller of the algebraic count and the prime

For $`I\subseteq\{0,\ldots,q-1\}`$ take the algebraic set

~~~math
        V_I=\left\{\sum_{a\in I}\sum_{i=0}^{n-1} c_{ai}\xi^{qi+a}:
                                             c_{ai}\in\{0,1\}\right\}.
~~~

Write $\bar V_I$ for its reduction at $x$. On all but $o(|\mathcal P|)$ primes we have, simultaneously at every indicated root, stride and subset,

~~~math
              \ln|\bar V_I|\ge
                    \min(\ln |V_I|,\ln p)-O(n/W^2).                  \tag{6}
~~~

To see this, fix $r,q,I$ and two different values of $V_I$. If their reductions agree at even one allowed root, the prime divides the nonzero norm of their difference. Its log absolute norm is at most $qnH+rd\ln(qn)$, so there are $O(L)$ possible primes of $n$ bits. Averaged over $\mathcal P$, the number of ordered distinct pairs agreeing at some root is at most $O(L)|V_I|^2/|\mathcal P|$. By Markov's inequality allow a factor $\exp(n/W^2)$ in this bound. There are at most $L^2 2^{\lfloor L\rfloor}$ tests, so a proportion $1-o(1)$ of primes pass them all. At each such prime, for any root add $|V_I|$ diagonal pairs to the upper bound and apply Cauchy–Schwarz to the sizes of the reduction fibers. This proves (6) by (5).

We also need a bound in the opposite direction for signed kernel values. Let $Z$ be the set of distinct algebraic readings of length $qn$ at $\xi$ with coefficients in $[-M,M]\cap\mathbb Z$ that reduce to zero at a given $x$. Then

~~~math
                    \ln|Z|\le(qnH-\ln p)_++O(n/W).                    \tag{7}
~~~

Indeed for each embedding $\sigma$ of $\mathbb Q(\xi)$ the modulus is at most $R_\sigma=Mqn\max(1,|\sigma\xi|)^{qn}$, and

~~~math
               \ln\prod_\sigma R_\sigma
                     = qnH+rd\ln(Mqn)=qnH+o(n/W).
~~~

Scale each real or complex coordinate by $1/R_\sigma$, using one complex coordinate for each conjugate pair. The distance in the maximum of the coordinate moduli between two distinct scaled points is at least $(p/\prod_\sigma R_\sigma)^{1/(rd)}$ since their original difference has nonzero norm divisible by $p$. The points lie in the unit ball, so disjoint balls of half that distance around them give the bound (7), with an extra $O(rd)$ absorbed by the error.

## Which class sums can be prescribed

Assume $bS\le n/100$. Then $bH\le1/100<\tfrac12\ln(49/48)$ by (4). Write $U$ for the length $n$ binary set at $\xi^q$ and $U^\pm$ for the corresponding set with digits $-M,\ldots,M$. The [small-measure binary lower bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and embedding boxes give

~~~math
                  bnH\le\ln |U|\le\ln|U^\pm|
                             \le bnH+rd\ln(CMn).                      \tag{8}
~~~

For the upper bound use degree at most $rd$, measure as in (4), and the fact that distinct integral values have distance at least one in some embedding. By (6) at $`I=\{0\}`$, the log count of the reduction $\bar U$ is at least $bnH-O(n/W)$.

The field $E'=\mathbb Q(\xi^g)$ contains $\xi^q$. The degree of $\xi$ over it is $g$ by irreducibility of $X^{r/g}-\beta$ and $X^r-\beta$ over $E$. Thus the powers $\xi^a$ for one index $a$ in each block are independent over $E'$, even though each block of $b$ indices itself spans only one dimension. Write $m=m(J)$ and $t=|J|$.

For the lower bound on the desired count, $J^c$ meets $g-m$ blocks. Retain only one index in each of them, allowing all the binary values there. Independence gives

~~~math
      \ln|V_{J^c}|\ge(g-m)\ln|U|\ge(g-m)bnH .
~~~

Take the product of one copy of $x^a\bar U$ for each $a\in J$ and one copy of $\bar V_{J^c}$. The sum of these entries ranges over at most $`\min(p,|V_{\{0,\ldots,q-1\}}|)`$ possibilities. By embedding boxes as before the log of the second cardinality is at most $qnH+rd\ln(Cqn)$. Within a fiber of the sum map, the first $t$ coordinates determine the last. Subtracting a fixed represented tuple from all the tuples in a largest fiber therefore gives distinct elements of $T_{q,J}(x)$, already with digits in $`\{-1,0,1\}`$. Taking logarithms and using (6) gives

~~~math
 \ln|T_{q,J}(x)|\ge
      tbnH+\min((g-m)bnH,\ln p)-\min(qnH,\ln p)-O(n/W).              \tag{9}
~~~

Here the loss from the $t$ separate coordinates can be absorbed in $O(n/W)$. In fact (6) gives error $O(n/W^2)$ for each, and $t\le L=o(W)$.

For the upper bound choose a signed word for each projected tuple and evaluate it at $\xi$. By (8) the log number of possibilities for the selected coordinates is at most $tbnH+O(n/W)$, even for digits through magnitude $M$. There is a second bound. First specify the entire algebraic sum, costing at most (7). This determines the algebraic sum on **each** block by the independence over $E'$. In every block fully contained in $J$, one can omit a single coordinate and recover it from the block sum. Hence

~~~math
 \ln|T_{q,J}(x)|\le
      (t-m)bnH+\min(mbnH,(qnH-\ln p)_+)+O(n/W) .                     \tag{10}
~~~

The main terms in (9) and (10) agree since $gb=q$. Replacing $nH$ by $S$ costs $O(L^2d\ln n)=o(n/W)$ by (4). This proves (1) and (2).

## Larger effective strides

When $bS>n/100$ we have $bH\ge 1/100-o(1)$ by (4), and $q\ge b\to\infty$. The [triangular Gaussian estimate](the-rank-of-the-residue-classes-in-one-signed-zero-sum.md#what-a-failure-forces-at-all-shorter-powers) gives

~~~math
         \ln|U|\ge n I(bH)
               \ge \tfrac34 n\min(bH,\ln2)
               \ge (3/400-o(1))n .
~~~

Here the Gaussian function $I$ is increasing on the nonnegative axis. Apply (6) to the single index zero. This gives $S_n(x^q)\ge(3/400-o(1))n$. The [successive exposure estimate](simultaneous-failure-of-the-one-class-test-at-a-single-multiplier.md#keeping-track-of-possible-nonzero-values) now gives

~~~math
             \ln |T_q(x)|\ge
                      S_n(x^q)-\frac{\ln p}{q-1}
                      \ge (1-o(1))S_n(x^q).
~~~

This is (3). The proof describes the required transition if uniform growth fails. Excluding these simultaneous counts remains open.

## One answer at many different roots and strides

There is also a joint test on the same primes after deleting a vanishing proportion. Use the canonical roots $x_r$ in $\langle y\rangle$. Let $\mathcal I$ be **any nonempty collection** of pairs $(r,q)$ in the theorem with

~~~math
             q\nmid r,\qquad b_{r,q}=q/\gcd(q,r),\qquad
                                 b_{r,q}S\le n/100.
~~~

Define

~~~math
       R_{r,q}=\frac r{\gcd(q,r)},\qquad
       D_0=\gcd_{(r,q)\in\mathcal I}R_{r,q},\qquad
       \theta=\min_{(r,q)\in\mathcal I}q/r.
~~~

Then on the same family simultaneously for all collections and every fixed $A>0$,

~~~math
       \boxed{\displaystyle
          \ln\left|\bigcap_{(r,q)\in\mathcal I}T_q(x_r)\right|
                    =D_0\theta S+o(S/L^A).}                           \tag{11}
~~~

For the lower bound each word can be supported on just the classes zero and $r\bmod q$. The upper bound allows digits through magnitude $M$. In particular one and the same nonzero residue can be prescribed at **all** indicated nondivisors simultaneously, with log count at least $(2-o(1))S/L$. This uses the actual intersections of subsets of the prime field.

### Comparing the marked values on a common basis

Fix all algebraic roots $\xi_r=\beta^{1/r}$ coherently using a single complex logarithm. A marked coordinate belongs to the field $E(\xi_{R_{r,q}})$ since $\xi_r^q=\xi_{R_{r,q}}^{b_{r,q}}$. For the union bound include all pairs with $b_{r,q}H\le1/100$, independent of the prime, which suffices by (4). By (8), the number of possible algebraic values even with the enlarged signed digits is at most $\exp(n/100+o(n))$ per pair. On the retained primes reductions are injective simultaneously on the **union** of these sets. Indeed to compare two values it suffices to reduce in $E(\xi_l)$ where $l$ is the lcm of the two root degrees, at most $L^2$. The reduction sending $\xi_l$ to the unique such root of $y$ in its subgroup exists by irreducibility, since the prime divisors of $l$ are at most $L$. It induces both required reductions. A nonzero difference has log absolute norm at most

~~~math
                         ld\ln(2Mn)+lLnH
~~~

by writing the values on powers of $\xi_l$ with exponents below $lLn$. Thus at most $O(L^3)$ primes of $n$ bits can identify this pair since $l\le L^2$. There are at most $L^4\exp(2n/100+o(n))$ comparisons. By (5) the exceptional proportion tends to zero.

Consequently a common residue has a common algebraic value. Take the lcm $l$ of all the $R_{r,q}$ in the collection. Although it can be large, no reduction in this larger field is needed. In the power basis of $\xi_l$ over $E$, the subfield $E(\xi_R)$ for $R\mid l$ has basis at the indices divisible by $l/R$. Their intersection is exactly $E(\xi_{D_0})$. Use a representation from a pair attaining $\theta$. At each embedding of this latter field the absolute value is at most

~~~math
                    Mn\max(1,|\sigma\beta|)^{n\theta},
~~~

by extending the embedding to the field of the representation. The common values are algebraic integers. Embedding boxes give log count at most $D_0\theta nH+D_0d\ln(CMn)$, proving the upper bound in (11).

### Two classes suffice for each request

Put $T=\lfloor n\theta\rfloor$. Fix $0\le c<D_0$. For a pair write $R=R_{r,q}$ and $b=b_{r,q}$. As $\gcd(b,R)=1$ and $D_0\mid R$, there is an $i_0\in[0,R)$ with $b i_0/R=h+c/D_0$ for an integer $0\le h<b$. Use the positions

~~~math
                   q(i_0+Rj),\qquad q(i_0+Rj)+r
                 \quad (j\ge0,\ h+bj+1\lt T).
~~~

After division of the indices by $r$ the second one gives $c/D_0+h+bj+1<T\le nq/r$, so both fit. The progressions are disjoint and only the first one is marked. Their powers of $\xi_r$ give, after removing the common factor $\xi_{D_0}^c$, two progressions at $\beta$ with exponents $h+bj$ and $h+bj+1$. They lie in $[0,T)$ and each contains at least $T/b-2$ terms.

Consider the binary sets on these two progressions for every pair in $\mathcal I$. Each has log size at least $TH-2bH$ by the binary bound at $\beta^b$ since its log measure is $bH\le1/100$. Each is contained in the same ordinary binary set $V$ of length $T$ at $\beta$, with $\ln|V-V|\le TH+d\ln(CT)$ by embedding boxes. By the [common difference argument](all-strides-at-the-first-binary-crossing.md#one-answer-common-to-many-strides), the intersection of their individual difference sets has log size at least

~~~math
                    TH-O(L^2(1+d\ln(CT))).
~~~

Indeed send a tuple of binary readings to all its differences from the first entry. The image has size at most $|V-V|^{2|\mathcal I|-1}$. Subtracting a fixed tuple from the largest fiber gives equal differences in every entry, all distinct as the tuple varies.

For each pair use the difference on the first progression and its negative on the second. This gives a signed zero sum with the prescribed first value times $\xi_{D_0}^c$. Different $c$ use disjoint positions within each pair since the fractional parts after dividing indices by $r$ differ. Choose independently for all $c$. The marked totals remain distinct by independence over $E$, then by the injectivity on the union proved above. Thus the log count is at least $D_0TH-O(L^3(1+d\ln(CT)))$. By (4) and the bounds on $D,W,L$, this proves (11).
