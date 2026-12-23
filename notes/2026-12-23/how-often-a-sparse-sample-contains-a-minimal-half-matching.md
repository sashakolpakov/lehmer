# How often a sparse sample contains a minimal half matching

The [finite test (22)](#a-finite-sum-of-positive-counts) is stated at the end. The [main expansion](#a-uniform-expansion-with-one-positive-remainder) separates witnesses with a bounded number of sites from the one probability that can still prevent uniform exponential growth. The [Tauberian comparison](#a-tauberian-interpretation-of-the-signed-coefficients) measures the remaining contribution using a single signed sum of Taylor coefficients. Equations (16) and (19) apply at the original prime and sampling scale without a parameter from the algebraic lift.

## An early probability bound at every prime

Let $x$ be nonzero in a prime field and take the positions $`V=\{0,\ldots,N-1\}`$. No order restriction is needed. Write $m$ for the largest number of positions on which all ordinary binary sums of powers of $x$ are distinct, and put $\rho=m/N$. Fix a sublist $I\subseteq V$ and a nonzero target $a$. For $J\subseteq I$ let $`\nu_J`$ be the law of the sum on a uniform subset of $J$. Call $J$ successful if

~~~math
                  O_a(J)=\sum_y\min(\nu_J(y),\nu_J(y-a))\ge 1/2 .
~~~

This is the [integer pairing test (1)](one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-counting-question-with-no-size-restriction). A **minimal witness** is a successful set with no successful proper subset. Success is increasing because adding a position convolves both laws with the same probability measure.

Retain each element of $I$ independently with probability $q$, giving a sample $`J_q`$. Write $D(J)$ for the union of **all** minimal witnesses contained in $J$. Denote by $`P_k(q)`$ the probability that $`|D(J_q)|\ge k`$. This includes both a single large witness and several small ones that cover at least $k$ sites between them.

**Theorem.** For every integer $k\ge1$,

~~~math
          \boxed{\displaystyle
              P_k(q)\le
                 \left(2\mathrm e^3\,224^{k-1}\frac q\rho\right)^k .}       \tag{1}
~~~

In particular if no set of fewer than $k$ positions can supply the half matching, (1) bounds the full probability of success. If there are small witnesses, testing just those below size $k$ approximates the probability of success with additive error at most (1). The error is uniform in $N$, the prime and the multiplier. At small $q/\rho$, choosing $k$ proportional to $\ln(\rho/q)$ gives an error at most $\exp(-c\ln^2(\rho/q))$ for some absolute $c>0$.

A consequence for enumeration is

~~~math
      \boxed{\displaystyle
       \#\{W\subseteq I: |W|=k,\ D(W)=W\}
                  \le (2\mathrm e^3\,224^{k-1}/\rho)^k .}                 \tag{2}
~~~

Indeed divide (1) by $q^k$ and let $q$ decrease to zero. Every successful set counted in (2) contributes its own disjoint outcome when the sample equals that set. In particular (2) bounds the number of minimal witnesses of size $k$. Although the bound grows rapidly in $k$, the number of possible locations $N$ enters only through $1/\rho$.

The [earlier bound (4)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) is linear in $q/\rho$ and will also control every experiment in which a bounded number of sites is forced into the sample. We use a low-degree estimate of the kind developed by [Keevash, Lifshitz, Long and Minzer](https://arxiv.org/abs/1906.05568). A direct proof with constants is included below.

## Conditioning on any small set

For any nonzero $y$ and any sublist sampled at density $q$, we have

~~~math
                            \mathbb E O_y(J_q)\le 2q/\rho.                 \tag{3}
~~~

To recall the argument, add a fresh word of $m$ independent bits on a list of $m$ dissociated powers multiplied by $y$ to a word on an independent mask of $2N-1$ positions, indexed from zero. Compute entropy in bits for each fixed mask. The resulting entropy is at least $m$, whereas the initial expected entropy is at most $(2N-1)q$. The increase at each new bit at $j$ is at most $`1-\mathbb E O_y(J_q)`$ on average. Keep just the noise on the sublist translated by $j$, which can only increase the information in the new bit. Scaling back by $x^j$ gives the shift $y$. Two conditional laws with overlap $u$ can transmit at most $1-u$ bits by separating their common part, which is independent of the input bit. Sum the increments to get (3).

Fix a failing set $B$ with $b$ positions. The matching fraction on it is a multiple of $2^{-b}$, hence

~~~math
                    1/2-O_a(B)\ge 2^{-b-1}.
~~~

Let $J$ be any set off $B$. In a maximum pairing on the union, split the pairs according to their two subsets $U,W$ on $B$, writing $s(U)$ for the sum on $U$. Pairs with $s(U)-s(W)=a$ have total normalized mass at most $`O_a(B)`$, by grouping the copies of each sum on $B$. For a fixed $U,W$ of any other type, the two lists of subsets of $J$ must match across a nonzero shift. Thus

~~~math
      O_a(B\cup J)\le O_a(B)+2^{-b}
                  \sum_{U,W\subseteq B:\ s(U)-s(W)\ne a}
                           O_{a-s(U)+s(W)}(J).
~~~

It follows from (3) and Markov's inequality that adding an independent density-$`q`$ sample from any sublist off $B$ gives

~~~math
          \Pr(B\cup J\text{ successful})\le 4^{b+1} q/\rho .            \tag{4}
~~~

For $b\ge1$ the gap is at least $2^{-b}$, so the right side can be halved. When $b=0$, the gap is exactly $1/2$, giving $4q/\rho$.

Now put $r=k-1$ and let $f$ be the indicator in $`P_k`$. Fix arbitrary values of up to $r$ inclusion indicators. Even if the forced sites already contain a small successful set, if $f=1$ at least one contained minimal witness must use a site outside the fixed positions. Its intersection $B$ with the fixed positions is **failing**, since it is a proper subset of that witness. Take a union bound in (4) over those possible intersections. For $r\ge1$ the result is bounded by

~~~math
       \frac q\rho\left(4+\sum_{b=1}^r\binom rb 2\cdot4^b\right)
               = (2\cdot 5^r+2)\frac q\rho
               \le 2\cdot 8^r\frac q\rho.                              \tag{5}
~~~

This proves a uniform bound $\delta=2\cdot8^r q/\rho$ for the conditional expectation of $f$ under every such restriction. We use (5) only for $r\ge1$.

## A low-degree inequality with explicit constants

Consider a Boolean function $g$ of independent density-$`q`$ indicators, $`0<q\le1/2`$. Assume that its mean under every restriction of at most $t$ coordinates, including the empty restriction, is at most $\delta$. Put $P=\mathbb E g$. Use the orthonormal basis consisting of products $`Z_A`$ of the independent standardized indicators $`Z_j=(Y_j-q)/\sqrt{q(1-q)}`$. Let $`h=\sum_{|A|\le t}c_A Z_A`$ be the orthogonal projection of $g$ to degree at most $t$. Then

~~~math
                   \|h\|_2^2\le P(28^t\delta)^{1/3}.                     \tag{6}
~~~

Indeed, for a set $S$ of size $s\le t$, put $`w_S=\sum_{A\supseteq S,\,|A|\le t}c_A^2`$. Take the alternating difference $`D_S g`$ over the $2^s$ assignments to $S$. Each basis term containing $S$ loses those variables and gains the factor $[q(1-q)]^{-s/2}$, and other terms vanish. By orthogonality and Cauchy–Schwarz,

~~~math
       w_S\le [q(1-q)]^s\mathbb E(D_Sg)^2
           \le (4q)^s\delta.
~~~

The last inequality uses $g^2=g$ on each restriction. For a single standardized indicator $Z$ and a fair sign $\epsilon$,

~~~math
        \mathbb E(u+vZ)^4
          \le \mathbb E(u+\sqrt{4/3}\,v\epsilon)^4+(3/q)v^4 .
~~~

Use $\mathbb E Z^4=1/(q(1-q))-3\le1/q$, $`|\mathbb E Z^3|\le1/\sqrt q`$ and $`4|u||v|^3/\sqrt q\le2u^2v^2+2v^4/q`$. Iterate this inequality one variable at a time. Choosing the error term at precisely the sites $S$ extracts the coefficient of $`Z_S`$ as a polynomial in the remaining variables. Thus

~~~math
\begin{aligned}
 \mathbb E h^4
 &\le \sum_{|S|\le t}(3/q)^{|S|}
       \mathbb E_\epsilon
       \left(\sum_{\substack{A\supseteq S\\ |A|\le t}}
              c_A\prod_{j\in A\setminus S}\sqrt{4/3}\,\epsilon_j\right)^4
 \\ &\le \sum_{|S|\le t}(3/q)^{|S|}16^{t-|S|}w_S^2
 \\ &\le 28^t\delta\|h\|_2^2 .
\end{aligned}
~~~

For the second line, a fair-sign polynomial with coefficients $`b_A`$ has squared fourth norm at most $`\sum_A3^{|A|}b_A^2`$. This follows by conditioning on the last sign, using $`\mathbb E_\epsilon(u+v\epsilon)^4\le(u^2+3v^2)^2`$, then applying the triangle inequality in $L^2$ and induction. For the last line, bound one factor $`w_S`$ by $`(4q)^{|S|}\delta`$. Each $`c_A^2`$ in the remaining factor then gets weight at most $`\delta\sum_{S\subseteq A}12^{|S|}16^{t-|S|}\le 28^t\delta`$. Finally $`\|h\|_2^2=\mathbb E hg\le P^{3/4}(\mathbb E h^4)^{1/4}`$ proves (6).

## Integrating the derivative

We prove a stronger bound. Fix any $`\ell<k`$ indicators of the original sample at arbitrary values, drawing the rest independently even at the endpoints. With $`A_k=2\mathrm e^3\,224^{k-1}`$ we have

~~~math
             \Pr(|D(J_q)|\ge k\mid\text{fixed values})
                         \le (A_k q/\rho)^{k-\ell}.                       \tag{7}
~~~

For $k=1$ this follows from (3) and Markov's inequality. For $k\ge2$ let $g$ be the restricted indicator and $P(q)$ its mean. We may assume $g$ is not identically zero. Apply (6) with $t=k-\ell-1$ and $\delta$ from (5), since at most $k-1$ indicators in total are fixed. For $`q\le q_0=\rho/(2\cdot224^{k-1})`$ this gives

~~~math
           \sum_{|A|\le t}\widehat g_q(A)^2
                    \le P(q)(q/q_0)^{1/3}.
~~~

Here hats refer to the density-$`q`$ orthonormal basis. Since $g$ is increasing and Boolean, each first difference is its own square. Differentiating the product expectation one coordinate at a time and using the same difference identity as above gives

~~~math
        q(1-q)P'(q)=\sum_A|A|\widehat g_q(A)^2
              \ge (k-\ell)P(q)(1-(q/q_0)^{1/3}).
~~~

Divide by $qP(q)$ and integrate to $`q_0`$, using $`P(q_0)\le1`$ and $`\int_0^{q_0}(q/q_0)^{1/3}\,dq/q=3`$. This proves (7), which is trivial above $`q_0`$. Taking $\ell=0$ gives (1).

## An expansion through any fixed degree

For $U\subseteq I$ put

~~~math
        c(U)=\sum_{T\subseteq U}(-1)^{|U|-|T|}
                         \mathbf1_{\{T\text{ successful}\}},
        \qquad c_j=\sum_{|U|=j}c(U).
~~~

If a position of $U$ belongs to no minimal witness in $U$, toggling it never changes success on a subset of $U$, so $c(U)=0$. Hence $c(U)\ne0$ requires $D(U)=U$. By inversion the success probability $`F(q)=P_1(q)`$ is the polynomial $`\sum_j c_jq^j`$. For every $k\ge1$,

~~~math
 \boxed{\displaystyle
     \left|F(q)-\sum_{1\le j\lt k}c_j q^j\right|
                      \le (2 A_k q/\rho)^k .}                           \tag{8}
~~~

Indeed on a sample with $`|D(J_q)|<k`$ inversion is already exact through degree $k-1$. On the remaining event use (1) to pay for the full indicator. For each $`j<k`$ use (2) to count the potentially contributing sets $U$, bound $`|c(U)|`$ by $2^j$ and use (7) after forcing $U$. The total error is at most

~~~math
        (A_kq/\rho)^k+
        \sum_{1\le j\lt k}(A_j/\rho)^j2^j q^j(A_kq/\rho)^{k-j}
                  \le (2A_kq/\rho)^k .
~~~

The same proof gives an expansion for an exactly uniform sample $J$ of $b$ out of $`L=|I|`$ positions, $1\le b\le L$. In falling factorial notation,

~~~math
       \left|\Pr(J\text{ successful})-
           \sum_{1\le j\lt k,\ j\le b}c_j\frac{(b)_j}{(L)_j}\right|
                   \le 6\left(\frac{4A_k b}{L\rho}\right)^k .          \tag{9}
~~~

If $2b>L$, one can instead use the same argument below with density one. For each $j$-set $U$ with $j\le b$ the probability of inclusion is $`(b)_j/(L)_j\le (b/L)^j`$. Given inclusion, compare the remaining $b-j$ sites with an independent sample of density $\min(1,2b/L)$ on $L-j$ sites. If $b>j$ and $2b\le L$, its size $X$ has mean $\mu\ge2(b-j)$ and second moment at most $\mu^2+\mu$. Cauchy–Schwarz gives $\Pr(X\ge b-j)\ge\mu^2/(4\mathbb E X^2)\ge1/6$. The other cases give probability one. By coupling initial segments of a uniform permutation and using monotonicity, the conditional tail is bounded by six times (7) at that density. This works also for $j=0$ and proves (9).

These estimates control the real remainder, even where summing the absolute bounds for all higher coefficients would diverge as the length grows. Their useful range still depends on $\rho$.

## Absolute coefficient bounds in the prime cycle

Now specialize to an odd prime $p$, $`N=\lceil\log_2p\rceil`$, $`\mathop{\mathrm{ord}}_p(x)\ge N`$, $a=x^i$ and $`I=V\setminus\{i\}`$. Fix any $k\ge1$, $1\le u\le k$ and any prescribed set $B\subseteq I$ of $k-u$ sites. There is an absolute $C$ such that

~~~math
 \boxed{\displaystyle
     \#\{U\supseteq B:|U|=k,\ D(U)=U\}
                 \le \exp\{Cku\}.}                       \tag{10}
~~~

In particular, **independently of the value of $\rho$**, the integer coefficient $`c_k`$ satisfies

~~~math
                     |c_k|\le \exp(C'k^2) .                   \tag{11}
~~~

In the range $`\rho\le c_0/k^2`$ with $`c_0>0`$ a sufficiently small absolute constant, the count in (10) is at most $(2k)^{C u}$ and $`|c_k|\le(2k)^{C k}`$. This stronger bound is the one relevant if the full binary sums have arbitrarily small growth.

Thus for each fixed degree there are only finitely many possible Taylor polynomials through that degree. The bound also applies when all the prescribed positions are chosen after the multiplier is known.

First, by (7) the left side of (10) is at most $`(A_k/\rho)^u`$. Fix the sites of $B$ to be present, divide by $q^u$ and pass to zero as for (2). This proves (10) if $`\rho\ge c_0/k^2`$, for any fixed absolute $`c_0>0`$.

In the remaining case write $`s=N^{-1}\ln |A_N|`$ for the logarithm per site of the number of ordinary binary sums on the full list. By the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail),

~~~math
             s\le \rho\ln(\mathrm e/\rho)
                 \le c_0 k^{-2}\ln(\mathrm e k^2/c_0).
~~~

Take $`c_0`$ sufficiently small. The [common lift of short returns](how-primitive-returns-control-the-early-chance-of-a-half-matching.md#short-returns-in-the-prime-cycle) then supplies a single nontorsion unit $\beta$ reducing to $x$ at a prime above $p$. Every signed zero relation on at most $k+1$ sites vanishes at $\beta$. Indeed the available cost cutoff $\exp(c\ln(1/s)/s)$ exceeds $k+1$ uniformly, since $\rho\ln(\mathrm e/\rho)\le 2\sqrt\rho$ for $\rho\le1$.

### Why the matching gives a nondegenerate equation

Order the sites of $U$ with $B$ first, and denote their exponents by $`j_1,\ldots,j_k`$, using increasing order within each part. Put $`z_l=\beta^{j_l-i}`$. For each minimal witness inside $U$, choose a half matching and collect its change rows in $`\{0,\pm1\}^k`$, extended by zero outside the witness. Every row $d$ satisfies $d\cdot z=1$ by the lift.

For each nonempty set of columns $E$ at least one row satisfies

~~~math
                          \sum_{l\in E}d_l z_l\ne0.                   \tag{12}
~~~

Otherwise take a minimal witness meeting $E$. Project its matching by forgetting the $v\ge1$ columns of the witness in $E$. All differences still equal the target, by reduction at $p$. Each projected word is now used at most $2^v$ times on each side. Grouping edges by their projected sum on the left bounds their number by $2^v$ times the maximum matching size on the remaining sites. Thus the smaller set still supplies a half matching, contradicting minimality.

Restrict the rows to the $u$ unknown columns. Select a basis from these restrictions and record the corresponding full rows. There are at most $`\sum_{r=1}^u3^{kr}`$ such records. For one record, write its equations as

~~~math
              M z_{\rm new}=b,
      \qquad b=\mathbf1-M_{\rm old}z_{\rm old}.
~~~

All the entries on the right are known. For every nonempty subset of the unknown columns, their sum weighted by the corresponding $`z_l`$ is a nonzero vector by (12) and the basis property. This includes the full set, so $b\ne0$.

There is a useful height bound on the unknowns. Order $`U\cup\{i\}`$ by exponent. For any two consecutive exponents $l,l+g$, take as $E$ the whole side of this gap away from $i$. By (12) some row, after including the term $-x^i$, has nonzero sums at $\beta$ on both sides. Divide the sum on the lower side by $\beta^l$. The resulting nonzero algebraic integer has absolute value at most $k+1$ under embeddings with $`|\beta|\ge1`$, and at most $`(k+1)|\beta|^g`$ under the others by using the upper side. Taking the norm gives $1\le(k+1)^d\exp(-gH)$, with $d=\deg\beta$ and $H=\ln M(\beta)$. Hence

~~~math
             |j_l-i|\,H/d\le k\ln(k+1)                                  \tag{13}
~~~

for every column. The left side is the absolute logarithmic height of $`z_l`$.

Choose a rational linear combination of the system avoiding zero on $b$ and on each of the nonzero weighted column sums for every possible completion of this record. Such a combination exists because there are finitely many site lists and a finite union of proper rational subspaces cannot exhaust the coefficient space. Divide by the combined right side to get one equation

~~~math
           a_1 Z_1+\cdots+a_u Z_u=1,\qquad Z_j\in\langle\beta\rangle ,
~~~

with the same coefficients for all completions and no vanishing nonempty subsum for any of them. Apply the [phase estimate (8)](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#merging-two-phases-at-a-time) with (13). It gives at most $(2k)^{C u}$ possibilities per record. Each solution determines the exponents because $\beta$ is nontorsion. Multiplication by the number of records proves (10), and $B=\varnothing$ together with $`|c(U)|\le2^k`$ proves (11).

### Removing the cost of recording the rows

In the common lift case we can count all the possible records together as follows. Restrict the list of possible new labels to $\beta^n$ for $`|n| H/d\le k\ln(k+1)`$. By (13) this loses nothing. The [rational span bound (10)](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#a-target-in-a-prescribed-rational-span) gives the following fact. For **any** list of at most $k$ old labels, the number of signed $m$-sets of possible new labels whose sum belongs to the rational span of those old labels, with no nonempty vanishing subsum, is at most $(2k)^{C m}$ for $m\le k$.

Start with the target label $1$ and the labels prescribed by $B$. Until all sites of a possible completion have been reached, let $E$ be the unreached columns. By (12) there is a row giving a nonzero sum on $E$. This sum belongs to the signed span of the old labels. Remove any vanishing subsums among its new terms until none remain. The result adds some $m\ge1$ new sites, drawn from the family just bounded. The choices along one sequence of step sizes cost at most $(2k)^{C u}$ and there are at most $2^u$ compositions of $u$. This proves the stronger estimate under the lift. In particular for $B=\varnothing$ the argument counts arbitrary unions of minimal witnesses of total size $k$ despite arbitrary overlaps.

## A polynomial cost per site in the Taylor remainder

There is also a useful improvement in the **order dependence** of (8). Use the [two settings for the component estimate](short-components-outside-the-original-half-matching-window.md#absence-of-short-returns-on-the-original-positions), with $a=x^i$, $`I=V\setminus\{i\}`$ and

~~~math
           h=H+d/N,\qquad B_K=\min\{\max\{K^2/h,3^K\},K^4/h\}.
~~~

In characteristic zero take a nontorsion unit of log measure $H\le1/10$ and degree $d$. In the prime case take $s$ sufficiently small and the parameters of the common lift used there. **No restriction on short returns** is imposed here. For every $k\ge1$, subject at primes to $k+1\le\exp(c\ln(1/s)/s)$, we have

~~~math
                    P_k(q)\le(C B_{k+1}q)^k.                            \tag{14}
~~~

We can assume $k\le N-1$, $`d<2N`$, and $`qB_{k+1}`$ smaller than a small absolute constant. The large-degree case for units gives no success at all, and the prime lift already has small degree.

Use the [random components and order of disclosure](short-components-outside-the-original-half-matching-window.md#components-of-a-random-list) with $K=k+1$. We give the modification in detail. Sample a host $R$ at density $2q$ on $[0,2N)$. Join sites lying in a common primitive signed return of fewer than $K$ terms supported on $R$. Let $Y$ be the total of fair bits on $R$ and $`Y_C`$ their partial sums on components. Two bounds proved there give

~~~math
 \begin{aligned}
    \Pr(|C(j)|\ge K\mid j\in R)&\ll(C B_K q)^k,
    \\ \mathbb E \mathsf H((Y_C)_C\mid Y,R)&\ll Nq(C K^2 q/h)^k .
 \end{aligned}
~~~

The second line denotes the mean of the fixed-host conditional entropy in nats. Neither bound uses any absence of returns on the original list.

For $`i\le j<i+N`$ with $j\in R$, take an independent half sample of $R\cap[j-i,j-i+N)$ off $j$. Test $`|D|\ge k`$ there at target $x^j$. The expected number passing is $`2qN P_k(q)`$ by translation. Large components already cost at most the desired amount by the first bound.

For each small component $C$ expose $`Y_C`$ in increasing order of independent uniform priorities, leaving the large components until last. Conditional on the priority of $C$ being at most $2^{-K}$, couple the half sample at $j\in C$ so that all other components it hits are later. Indeed, at fixed priority $v\le2^{-K}$, each other small component is hit independently with probability at most $1-2^{-K}\le1-v$. One may couple separately for each $j$ when bounding the same mean contribution.

If the sample passes, some minimal witness $W$ uses sites outside $C$ because $`|C\setminus\{j\}|\le k-1`$. Choose it by the sites alone. Disclose the bits outside $`W\cup\{j\}`$, which determines all earlier component sums. Given these disclosures and $Y$, the minimum error probability for predicting the bit at $j$ is $`O_{x^j}(W)/2\ge1/4`$, by the binary testing formula. With $`Y_C`$ as well, one can use just the sum on $`(W\cap C)\cup\{j\}`$. This gives error at most $`O_{x^j}(W\cap C)/2`$, **below** $1/4$ by at least $2^{-k-1}$. Indeed the intersection is failing, its overlap has denominator dividing $2^{k-1}$, and an empty intersection gives error zero.

Guessing the most probable $`Y_C`$ before using this last predictor increases its error by at most the probability of guessing $`Y_C`$ incorrectly. That probability is bounded by the conditional entropy of $`Y_C`$, since $`1-\max p_l\le-\ln\max p_l\le\mathsf H(p)`$. Thus on every passing choice of sites, the entropy of $`Y_C`$ conditional on $Y$ and the earlier sums is at least $2^{-k-1}$, by conditioning further on the disclosed bits. The coupling, test and choice of $W$ are independent of all bits.

Average this bound over priorities and samples. There are at most $k$ tested sites per small component and the priority restriction costs $2^K$. By the chain rule the expected number passing on those components is bounded by $k2^{K+k+1}$ times the second entropy bound. Divide by $2qN$ and absorb factors exponential in $k$ into $C^k$. This proves (14).

### Bounding the full error without conditioning on any witnesses

For $2k\le\exp(c\ln(1/s)/s)$ at primes and for all $k\ge1$ at units,

~~~math
 \boxed{\displaystyle
       \left| F(q)-\sum_{1\le j\lt k} c_jq^j \right|
                 \le \left(\frac{Ck^4q}{h}\right)^k .}                 \tag{15}
~~~

For a given sample $J$ let $`D_{<k}(J)`$ be the union of its minimal witnesses of size less than $k$. Every contributing $U\subseteq J$ in the truncated inversion lies in this union. The truncation is exact unless $`|D(J)|\ge k`$. On this event, if $`|D_{<k}(J)|<k`$, its absolute value is bounded by $3^k$ by summing $`2^{|U|}`$ over the subsets of that union. If $`|D_{<k}(J)|\ge k`$, each contributing $U$ extends to some $W\subseteq J$ with

~~~math
                   D(W)=W,\qquad k\le |W|<2k
~~~

by adding small witnesses until first reaching size $k$. Each $W$ accounts for at most $`3^{|W|}`$ in absolute value. Divide (14) at order $l$ by $q^l$ and let $q$ decrease to zero to count these $W$ of size $l$. The mean error is at most

~~~math
       (1+3^k) P_k(q)+\sum_{l=k}^{2k-1}3^l(C B_{l+1}q)^l .
~~~

This gives (15) when $`C_1 k^4 q/h\le1`$ for a sufficiently large $`C_1`$. In the complementary range apply the same counting bound at each $`l<k`$ directly to the Taylor polynomial, adding one for the indicator. Increasing the absolute constant gives (15) there too.

For $N\ge2$ and an exactly uniform sample of $b$ sites among $N-1$, replace $q$ on the right of (15) by $b/(N-1)$ and $q^j$ on the left by $`(b)_j/(N-1)_j`$ for $j\le b$, dropping later terms. Indeed each $W$ of size $l$ has probability at most $(b/(N-1))^l$ of inclusion, and for the first term use the coupling of (9), which changes only the absolute constant.

When $q/h$ is small, taking $k$ a sufficiently small constant times $(h/q)^{1/4}$, rounded down and subject to the prime cutoff, gives error $\exp(-c'(h/q)^{1/4})$. This holds even with small witnesses present.

## The numerical exponent used below

The phase and rational span estimates permit a concrete choice of the exponent in the remaining bounds. The following check applies for $k\ge2$. In the [rational span estimate (10)](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#a-target-in-a-prescribed-rational-span), the dimension parameter $V$ is at most $2k$ and the height bound is $B=k\ln(k+1)$. We have

~~~math
      32V^4\le(2k)^7,\quad
      1+4B\le(2k)^3,\quad
      22V^6\le(2k)^9 .
~~~

Thus $\epsilon^{-1}\le(2k)^{336}$ there, and the cost per new term in the count is at most $(2k)^{348}$. The same bound works in the phase estimate (8). Paying two for the sign, two per site for compositions and even three per site for absolute inclusion and exclusion costs gives a base at most $(2k)^{352}$. Hence in the common lift range both the counts of minimal witnesses and of all unions of total size $k$, even multiplied by $3^k$, are bounded by $(2k)^{352k}$. For $\alpha=1/1024$ we have $(2q^{-\alpha})^{352} q\le\sqrt q$ for all sufficiently small $q$.

## An absolute bound for matchings with short changes

Return to an eligible prime and any reserved site $i$. Take $\alpha=1/1024$. There is an absolute $C$ with the following property. Let $q$ be the retention probability, or $q=b/(N-1)$ for a uniform sample of $b$ sites. Write $w(J)$ for the minimum number of nonzero entries in a signed representation of $x^i$ on $J$, using coefficients $0,\pm1$, with value $+\infty$ if there is none. Let $`\pi_i`$ indicate whether $-x^i$ occurs among the other positions. Then for $`0<q\le1`$,

~~~math
 \boxed{\displaystyle
       \pi_i q\ \le
       \ \Pr(J\text{ successful and }w(J)\le q^{-\alpha})
                         \ \le\ \pi_i q+C q^2 .}                      \tag{16}
~~~

There is at most one opposite site by the order assumption. Its inclusion alone gives a half matching. In particular the linear term is exact to quadratic error.

To prove the upper bound take $R=\lfloor q^{-\alpha}\rfloor$ and assume $q$ small enough that $R\ge2$. If $`\rho\ge c_0/R^2`$, then on missing the opposite site any success requires a witness of size at least three. Indeed a two-site sample with weights $a,b$ and no singleton success can use only differences $\pm a\pm b$. At most one of the four ordered complementary pairs gives the nonzero target, since the weights are nonzero in odd characteristic. One pair out of four is insufficient. Thus (1), or the coupling in (9), bounds this probability by $O((qR^2)^3)=O(q^2)$ for $\alpha\le1/6$.

If $`\rho<c_0/R^2`$, use the common lift in (10) with $k=R$. A shortest signed representation of length $l\le R$ has no zero subsum, and together with the target it gives a primitive relation in the lift. The same gap proof as for (13) bounds each exponent relative to the target in height by $l\ln(l+1)$. For $l\ge2$ the [phase estimate](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#merging-two-phases-at-a-time) bounds the number of candidates, including signs, by $`(2l)^{352l}`$. The probability of including any prescribed $l$ sites is at most $q^l$. With the stated $\alpha$ we have $`(2R)^{352}q\le\sqrt q`$ for all sufficiently small $q$. The terms $l=2,3$ contribute $O(q^2)$, and the sum for $l\ge4$ is at most $`\sum_{l\ge4}q^{l/2}=O(q^2)`$. A one-site change needs the opposite site. This proves (16).

### The remaining long changes

If $J$ succeeds but is outside the event in (16), **every** matched pair differs on more than $q^{-\alpha}$ sites. In any half matching every specific change of length $l$ fixes $l$ input bits and thus occurs on at most a $2^{1-l}$ fraction of pairs. Consequently at least $2^{\lfloor q^{-\alpha}\rfloor}$ different signed changes are required. The [reflection estimate (4)](the-rank-of-the-changes-in-a-half-matching.md#the-reflection-estimate) also forces their real rank $r$ to satisfy

~~~math
                          r+\sqrt{2r}>q^{-\alpha}.
~~~

In particular, take $i=\lfloor N/2\rfloor$, $b=\lfloor N/K\rfloor$, $q=b/(N-1)$ and let $`L_K`$ be the upper limit, as $N\to\infty$, of the maximum over eligible inputs of the probability of

~~~math
                   J\text{ successful},\qquad w(J)>q^{-\alpha}.
~~~

There is a dichotomy. Under uniform exponential growth $`L_K\le\exp(-c\ln^2 K)`$ for all sufficiently large $K$. Indeed $\rho$ is then bounded below by the Sauer comparison. For large $K$ the long changes force $`|D(J)|`$ to exceed a small constant times $\ln K$, so (1) at that order and the prefix coupling of (9) give the result. If growth fails then $`L_K=1`$ for **every** $K\ge2$. By the [growing exclusion of short relations](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#a-growing-exclusion-in-the-prime-cycle) we may choose a sequence with vanishing log count per site and length of the shortest relation tending to infinity. Success tends to one at each fixed $K$ by the [single-size test](one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-single-prescribed-sample-size). On this sequence every target representation eventually has more than $q^{-\alpha}$ sites.

Thus it suffices to bound $`L_K`$ strictly below one for even a single $K$. The estimate (16) handles the complementary short changes. It does not control $`L_K`$ itself.

## A Tauberian interpretation of the signed coefficients

The Taylor coefficients need not be nonnegative. Nevertheless their tail has a particular **signed** sum that measures the growth parameter to within constant factors. Work at the same eligible inputs, for any fixed integer $a\ge1$ (here $a$ is an order, with the target still $x^i$). Put

~~~math
        S_a=\sum_{j>a}\frac{c_j}{j-a}
        =\int_0^1\left(F(q)-\sum_{j=1}^a c_j q^j\right)
                                                    \frac{dq}{q^{a+1}} .
~~~

This subtracts the first $a$ Taylor terms before integrating at zero. For suitable positive constants depending only on $a$,

~~~math
        \boxed{\displaystyle c(a)\rho^{-a}\le S_a+C(a)
                                      \le C'(a)\rho^{-a}.}             \tag{17}
~~~

In particular a uniform **upper** bound on just one of these signed sums would suffice for exponential growth. Each fixed initial segment of the sum is already uniformly bounded by (11).

Here is a more precise comparison. Independently label the sites of $I$ uniformly in $[0,1]$ and include them in order of their labels. Let $\tau$ be the first label at which at least $a+1$ sites belong to the union of the contained minimal witnesses. Use $\tau=1$ if this never happens. Then

~~~math
       S_a=\frac{\mathbb E\tau^{-a}-1}{a}
             +\begin{cases}
                 O(\ln(\mathrm e/\rho))&a=1,
                 \\ O_a(\rho^{-a+1/a})&a>1 .
               \end{cases}                                             \tag{18}
~~~

Indeed the first term is the integral of $`P_{a+1}(q)`$ against $dq/q^{a+1}$, by integration for each $\tau$. The difference of the integrands before weighting is at most $`O_a((q/\rho)^{a+1})`$ in absolute value by (8) and (1). It is also $`O_a(q)`$, since the truncated polynomial has bounded coefficients by (11), while $`F(q)-P_{a+1}(q)`$ requires a witness of size at most $a$ and (10) bounds their number uniformly. Split at $q=\rho^{1+1/a}$ and integrate these two bounds respectively. This proves (18).

By (1) and the trivial bound one, the main term is $`O_a(\rho^{-a})`$ on splitting its integral at $\rho$. For the lower bound, the [late stopping tail (1)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#a-stopping-time-in-the-prime-cycle) shows that for some absolute $L$ and all sufficiently small $\rho$, the first $\lceil Lm\rceil$ sites in a uniform permutation succeed with probability at least $3/4$. At density $q=4L\rho$ a binomial sample has at least that many sites with probability at least $3/4$, by the variance bound and increasing $L$ if needed. Thus $F(q)\ge1/2$. Since $`F(q)-P_{a+1}(q)=O_a(q)`$, the latter probability is at least $1/4$ for sufficiently small $\rho$. Integrating from $q$ to $2q$ gives a lower bound of order $\rho^{-a}$. The errors in (18) are smaller in order, and on the remaining range $\rho$ is bounded below so an additive constant suffices. This proves (17).

The [binary Sauer comparison](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-abel-and-tauberian-comparisons) makes $\inf\rho>0$ equivalent to uniform exponential growth. We have estimated the signed sum in terms of $\rho$ and proved absolute bounds for the individual coefficients. A uniform bound for the whole sum is open.

## A uniform expansion with one positive remainder

We can make the error independent of the growth parameter by keeping one event explicit. For $`0<q<1`$ put $R=\lfloor q^{-\alpha}\rfloor$, with $\alpha=1/1024$ as in (16). Define

~~~math
        E(q)=\Pr\big(J_q\text{ succeeds but no subset of }J_q
                           \text{ of size at most }R\text{ succeeds}\big).
~~~

This event includes any success with $`w(J_q)>q^{-\alpha}`$. A signed representation on a small set alone need not produce a half matching.

**Theorem.** For some absolute $\lambda,c>0$ and $r=\lfloor\lambda\ln(1/q)\rfloor$, uniformly at the eligible primes and positions as $q$ decreases to zero,

~~~math
 \boxed{\displaystyle
             F(q)=\sum_{1\le j\lt r}c_jq^j+E(q)
                          +O\!\left(e^{-c\ln^2(1/q)}\right).}           \tag{19}
~~~

For a uniform sample of $b$ sites and $q=b/(N-1)$, the same holds with the events evaluated on that sample and the weights $q^j$ replaced by $`(b)_j/(N-1)_j`$ for $j\le b$, zero otherwise.

If $`\rho\ge c_0/R^2`$, use (8) and (1), since the event in $E(q)$ implies $`|D(J_q)|\ge r`$ for small $q$. Both bounds are at most

~~~math
                    \left(C\,224^r q^{1-2\alpha}\right)^r .
~~~

This has the required size for $\lambda$ sufficiently small. For fixed sample sizes apply (9) and its coupling.

If $`\rho<c_0/R^2`$, use the stronger estimate after (11) through degree $R$. The probability of containing a minimal witness of size from $r$ through $R$ is at most

~~~math
                   \sum_{j=r}^R (2j)^{352j}q^j
                        \le \sum_{j=r}^R q^{j/2}
~~~

with the stated $\alpha$. It remains to estimate the probability of containing a witness of size below $r$. The Taylor coefficients through degree $r-1$ for this truncated event are exactly $`c_j`$, since it gives the same answer on all sets smaller than $r$. In each sample on which the union of witnesses smaller than $r$ has size below $r$, truncated inversion is exact for this event. Otherwise each contributing set, including the empty set to pay for the indicator, extends to a union $W$ of size from $r$ to $2r-2$ of these witnesses. As for (15), the error is at most

~~~math
                    \sum_{j=r}^{2r-2}(2j)^{352j}q^j .
~~~

Since $2r\le R$ for small $q$, this is also at most $`\sum_{j\ge r}q^{j/2}`$ with our choice of $\alpha$. These arguments only use upper bounds $q^j$ on inclusion probabilities and apply unchanged to fixed-size samples. This proves (19).

A consequence for each fixed $a\ge1$ in the independent experiment is

~~~math
 \boxed{\displaystyle
             S_a=\int_0^1 E(q)\,\frac{dq}{q^{a+1}}+O_a(1).}           \tag{20}
~~~

Indeed by (11), taking $\lambda$ smaller if necessary, the terms in (19) of degrees $a+1$ through $r-1$ have total absolute value $`O_a(q^{a+1})`$. To see this, the majorants $\exp(C'j^2)q^j$ decrease by a factor at least two at every step up to $r$ for small enough $q$. The last error in (19) is also $`O_a(q^{a+1})`$. Integrate the difference after subtracting the first $a$ terms. Away from zero (11) bounds those finitely many terms and the two probabilities are bounded by one.

For $a=1$ we may replace $E(q)$ in (20) by exactly the probability of success with **no short change**. Indeed any such success lies in the event for $E(q)$. Its complement within that event requires a short representation and misses the opposite site, since the latter alone would succeed. By (16) this difference has probability $O(q^2)$, which is integrable against $dq/q^2$. In particular,

~~~math
 \boxed{\displaystyle
      \sum_{j\ge2}\frac{c_j}{j-1}
        =\int_0^1 \Pr\big(J_q\text{ successful},
                           \ w(J_q)>q^{-\alpha}\big)\,\frac{dq}{q^2}
            +O(1) .}                                                   \tag{21}
~~~

Equations (17) and (20) identify the entire possible divergence of the regularized sum with one **positive** integral. It suffices to bound $`\int_0^1 E(q)\,dq/q^2`$ uniformly. Even the weaker assertion that $\sup E(q)$ over all eligible inputs is bounded away from one along some sequence $q\downarrow0$ would suffice. Indeed (19) and (11) give $F(q)=E(q)+O(q)$ uniformly. If growth fails, (17)'s stopping-time argument gives $F(q)\to1$ along a sequence of inputs with $\rho\to0$ for each fixed $q>0$, using the exponential late tail and binomial concentration. Hence $\sup E(q)\ge1-O(q)$ in that case. Under uniform growth, (1) instead gives $\sup E(q)\le\exp(-c\ln^2(1/q))$ for small $q$. The uniform bound on this event remains open.

## A finite sum of positive counts

Take any odd prime $p$, put $`N=\lceil\log_2p\rceil`$ and take $x$ of order at least $N$ modulo $p$. Reserve one site $i$ among $0,\ldots,N-1$. Let $m$ be the maximum size of a set of sites all of whose subsets have distinct sums of the associated powers of $x$. Let $n=N-1$, and for $2\le b\le n$ let $`J_b`$ be uniform among the $b$-sets off $i$. For a sample $J$ let $`r_J(y)`$ count its subsets with sum $y$. Success means $`2\sum_y\min(r_J(y),r_J(y-x^i))\ge2^{|J|}`$. Let $w(J)$ be the smallest size of the symmetric difference of two subsets whose sums differ by $x^i$, taking infinity when no such pair exists. Write

~~~math
       T_b=\Pr\big(J_b\text{ successful},
                              \ w(J_b)>(n/b)^{1/1024}\big).
~~~

Then for all eligible inputs and all reserved sites,

~~~math
 \boxed{\displaystyle
         1+n\sum_{b=2}^n\frac{T_b}{b(b-1)}\asymp\frac{N}{m}.}          \tag{22}
~~~

All constants are absolute. The count in $`T_b`$ tests the ordinary half matching and forbids **any** pair of subsets with the target difference and with symmetric difference of size at most $(n/b)^{1/1024}$. No choice of a particular matching enters either test.

Indeed put $`F_b=\Pr(J_b\text{ successful})`$. The linear coefficient of $F$ is $`\pi_i`$, since precisely the opposite site can succeed on its own. Condition on the size of the independent sample. For every $b$, the probability of including the opposite site at that size is $`\pi_i b/n`$. Subtract this contribution before integration. The terms for $b=0,1$ are then zero. For $b\ge2$ we have

~~~math
         \binom nb\int_0^1 q^{b-2}(1-q)^{n-b}\,dq
                     =\frac{n}{b(b-1)}
~~~

by the elementary beta integral. Consequently

~~~math
          S_1=n\sum_{b=2}^n\frac{F_b-\pi_i b/n}{b(b-1)}.
~~~

In particular $`S_1`$ is nonnegative. By (16) $`0\le F_b-\pi_i b/n-T_b\le C(b/n)^2`$. The weighted sum of the errors is bounded by $`(C/n)\sum_{b=2}^n b/(b-1)\le 2C`$. Combining with (17), and using the added one to handle bounded $N/m$, proves (22). For $n=1$ the sum is empty and the comparison is immediate.

For $i=\lfloor N/2\rfloor$, an absolute upper bound on the left of (22) is therefore necessary and sufficient for uniform exponential growth. This is the remaining finite-group inequality.
