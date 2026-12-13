# Distinct subset sums across failing power prefixes at one order

For a prime $p$, write $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$. For $x\in\mathbb F_p^\times$ let $B_a(x)$ count the largest number of original sites that can be retained with total nonempty weight at most one at each residue, where a subset of size $k$ contributes $2^{-k}$. Write $D(E)$ for the largest number of elements of a finite set $E\subset\mathbb F_p$ with all their subset sums distinct. Fix $0<\delta<0.67$. A multiplier is marked if $B_a(x)<\delta a$. Use every prime $q\in[Q,2Q]$ as a step, with $Q=\lceil\sqrt a\rceil$, and write $s$ for the number of steps. A complete star at an order coprime to the steps consists of a marked center and its marked inverse $`q`$th powers at every step, all at this order. [Prime-step stars and propagation](prime-power-steps-split-the-failing-multipliers-into-stars.md)

Suppose one eligible input strictly fails at this threshold. On a positive proportion of primes in every sufficiently large dyad there is an odd squarefree order $R>\sqrt p$, coprime to every step, with the following properties.

* There are $\gg\sqrt a$ different complete stars. From **each leaf of each** one can select $\gg a$ sites of its own list of $a$ powers. All the selected residues across all these leaves have order exactly $R$. With $s\asymp\sqrt a/\ln a$ steps, there are $\gg a/\ln a$ leaves and $\gg a^2/\ln a$ selected sites.
* Let $E$ be the set of selected residues. All the integer sums $\sum_{w\in E} c_w w$ with $|c_w|\le P=\lfloor p^{\exp(-C\sqrt a)}\rfloor$ are different. For **every nonzero point** $v$ in this coefficient box, all $2^a$ subset sums of $1,v,\ldots,v^{a-1}$ are distinct. This includes the individual selected powers of the marked leaves. Only the selected axes are required to have exact order $R$.
* If all marked multipliers of this order may supply rows, one can use $\gg a$ rows supplying $\gg a$ sites each, with all $\gg a^2$ sites jointly dissociated. At these same primes all nonzero points of the corresponding coefficient box are again fully dissociated as multipliers, with $P=\lfloor\exp(\sqrt{\ln p})\rfloor$.

On a positive proportion of the same primes, both boxes can be enlarged to have cardinality at least
```math
                     p\,2^{-S}\exp(-C_1a)=p^{1-o(1)},
```
where $S$ is the number of chosen sites in the respective construction. They remain proper, and every nonzero point still has all $2^a$ sums at its own powers. The enlargement follows by counting the prime divisors of the individual forbidden equalities. If repeated representations are allowed, for every fixed $\xi>0$ a larger box has at least $p/(3(\ln p)^{1+\log_2 3+\xi})$ distinct residues, and every nonzero coefficient vector still gives a fully dissociated multiplier. A proportion $1-o(1)$ of the coefficient vectors have distinct images after removing all vectors in collisions. A lower bound by a fixed positive proportion of the field would be stronger.

The constants and the prime proportion can depend on the fixed failing input and threshold. For a finite test let $E_{p,R}$ be the union of the **entire first $a$ powers** of the leaves of all complete marked stars at $R$, counting each residue only once. A sufficient condition for the uniform fraction is that for one fixed positive $\delta<0.67$ the lower limit of the dyadic prime mean of
```math
           \max_R \frac{D(E_{p,R})}{a^{3/2}s}
```
is zero. Here $R$ ranges over the indicated odd squarefree orders above $\sqrt p$, and the empty maximum is zero. The first assertion forces a positive lower limit under a strict failure. A sub-square-root bound on the mean maximum count of complete stars implies this condition, since a single star supplies at most $as$ sites. The joint-rank test permits stars whose power lists overlap. The joint-rank upper bound at a fixed threshold remains open.

## Common radical and exact factorization of the joint cube

Fix a nontorsion unit $\alpha$ supplied by the failing block. Let $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, and $f$ be its minimal polynomial. There is a fixed positive integer $b$ such that $f(T^L)$ is irreducible whenever $(L,b)=1$. For any prescribed $\varepsilon>0$ a positive proportion of primes in every sufficiently large dyad have a scalar reduction $y$ of $\alpha$ of odd squarefree order $R>\sqrt p$, with $R$ coprime to all steps. For some fixed $c>0$, all $z_j=y^{1/j}$ in the subgroup $\langle y\rangle$ at $j\le ca$ coprime to $R$ are marked. At most $\varepsilon h$ of the integers up to $h$ fail coprimality to $R$ for each $1\le h\le ca$. The previous coefficient-box result applies to the inverse powers $z_j$ themselves. [Irreducible radicals and the earlier box](testing-one-exact-squarefree-order-with-no-small-prime-factors.md#additive-independence-among-the-inverse-powers) · [Positive proportion with prescribed steps](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

Take any nonempty set $J$ of integers up to $a$ coprime to $bR$. Put $L=\mathop{\mathrm{lcm}}(J)$, let $z$ be the unique $`L`$th root of $y$ in $\langle y\rangle$, and take a native root $\beta^L=\alpha$. The polynomial $f(T^L)$ is irreducible of degree $dL$ and vanishes at $z$ modulo $p$. For $j\in J$ we have $z_j=z^{L/j}$ by uniqueness. Its $`i`$th power has native lift $\beta^{L i/j}$. For $0\le i<a$ these describe the sites in the entire union. Before specializing, identical rational exponents give identical elements, and different exponents give different elements since $\beta$ is nontorsion.

Suppose $aL\ln(2a)=o(\ln p)$. Every binary equality among the sites specializes in both directions. Indeed a signed difference $G(T)$ of the joint sums has coefficient one-norm at most $2a|J|$ and degree at most $aL$. If it does not vanish at $\beta$, its nonzero integer resultant with $f(T^L)$ has log absolute value at most $dL\ln(2a|J|)+aL\ln M(\alpha)<\ln p$ at sufficiently large primes. A modular zero would give divisibility by $p$. If it vanishes at $\beta$, irreducibility gives the modular equality. This applies to every such difference at once. In particular site equalities also specialize exactly.

For the union of sites as a set, let $\theta$ range over the distinct fractional parts of $i/j$ for $j\in J$, $0\le i<a$. Let $h_\theta$ be the largest $1+\lfloor i/j\rfloor$ at that fractional part. The powers in this class are precisely $\beta^{L\theta}\alpha^k$ for $0\le k<h_\theta$. Indeed a row attaining the largest exponent also supplies every earlier exponent of this class. The factors $\beta^{L\theta}$ are distinct members of the $K$-basis $1,\beta,\ldots,\beta^{L-1}$. For any list $V$ write $\Sigma(V)$ for its ordinary subset sums including zero, and $V_h(y)=(1,y,\ldots,y^{h-1})$. If $`E_J=\bigcup_{j\in J}\{z_j^i:0\le i<a\}`$, then
```math
       |\Sigma(E_J)|=\prod_\theta |\Sigma(V_{h_\theta}(y))|,
       \qquad D(E_J)=\sum_\theta D(V_{h_\theta}(y)).
```
Here $D$ for a list counts positions. Two choices coincide exactly when every class gives the same endpoint. This proves the product, and independent choices of dissociated masks in the classes give the sum. For the reverse bound restrict any global dissociated selection to each class.

## Choosing original sites at one common exact order

Choose a conjugate of $\alpha$ equal to $\rho e^{i\varphi}$ with $\rho>1$ and $|\varphi|\le\pi$. Fix a sufficiently small $0<\eta<1/4$ depending only on $\rho$, as quantified below. We will take the axes
```math
          z_m^i,\qquad \tfrac12\le i/m\le\tfrac12+\eta,
                       \qquad (i,m)=(i,R)=1.                         \tag{1}
```
Distinct reduced fractions certify distinct basis directions. The last coprimality gives exact order $R$.

There is a fixed $\kappa>0$ depending only on $b$ such that for all large $T$, a positive proportion (depending only on $b$) of the integers $T/2<j\le T$ satisfy $(j,b)=1$ and $\varphi(j)/j\ge\kappa$. In fact the progression $1\bmod b$ contributes at least $T/(3b)$ choices. The sum over $j\le T$ of $`\sum_{\ell\mid j,\,\ell\text{ prime}}1/\ell`$ is at most $T\sum_{k\ge2}k^{-2}<T$. Removing terms for which the inner sum exceeds $12b$ costs at most $T/(12b)$ choices. The inequality $\ln(1-1/\ell)\ge-2/\ell$ permits $\kappa=e^{-24b}$. Fix the tolerance $\varepsilon$ smaller than $1/(10b)$ and $\eta\kappa/10$ in the positive-proportion theorem. The extra restriction $(j,R)=1$ costs at most $\varepsilon T$.

With the resulting $c$, take $T=\lfloor\min(c,1/4)a/(2Q)\rfloor$. Each remaining $j$ gives one center $z_j$ of a complete star, with leaves of index $m=qj$ as $q$ runs over all the steps. They are all marked since $qj\le ca$ and $(qj,R)=1$. The indices $m$ are distinct across all chosen pairs, since $j<Q$ and $q$ is prime. The corresponding vertices are different since $m\le ca<R$ after decreasing $c$, and the graph theorem puts the different centers in different stars. Every such $m$ is comparable to $a$ with fixed positive constants and satisfies $\varphi(m)/m\ge\kappa/2$. In (1) the interval supplies $\eta\varphi(m)+O(2^{\omega(m)})$ integers coprime to $m$, by inclusion-exclusion. The error is at most a constant times $\sqrt m$ since the divisor count is at most $2\sqrt m$. Imposing $(i,R)=1$ loses at most $\varepsilon m$. This leaves $\gg a$ sites per leaf. All site exponents are less than $a$, since $m<a$.

The least common multiple $L$ of the selected leaf indices divides $\mathop{\mathrm{lcm}}(1,\ldots,T)\prod_{Q\le q\le 2Q}q$ with the product over primes. Thus $\ln L=O(\sqrt a)$ by the elementary Chebyshev estimate for the sum of prime powers in the logarithm of a least common multiple. Moreover $(L,bR)=1$, since $q$ eventually exceeds the fixed $b$. This proves the asserted counts of centers, leaves and axes.

For the version using all marked rows take $T=\lfloor c' a\rfloor$ with a fixed $0<c'<\min(c,1/4)$ sufficiently small that $\ln\mathop{\mathrm{lcm}}(1,\ldots,T)\le (\ln2)a/4$ eventually. Use the same good indices $j\in(T/2,T]$ themselves for $m$, and (1) gives $\gg a$ sites per row. Here $L\ll (\ln p)^{1/4}$ since $\ln p\asymp2^a$.

## The coefficient box and the power tests at every point in it

Write $H=\ln M(\alpha)$, let $S$ be the number of selected axes, and use $P$ from the corresponding statement. In both constructions $S\le a^2$ and
```math
           aL\big(\ln(2aSP)+H\big)=o(\ln p).                        \tag{2}
```
For the leaf construction take $C$ larger than the implied constant in $\ln L=O(\sqrt a)$. For the other rows use $L\ll(\ln p)^{1/4}$ and $\ln P\le\sqrt{\ln p}$. Integer differences of coefficient vectors give polynomials $U(T)$ of degree less than $L$ with coefficient one-norm at most $2SP$. A nonzero such polynomial cannot vanish at $\beta$. Its resultant bound from (2) therefore proves injectivity of the entire coefficient box modulo $p$.

Consider a nonzero coefficient vector $c$, and its native value $v'=\sum_\theta c_\theta\beta^{L\theta}$ for the reduced fractions in (1). For a signed word $W$ of width $a$, the polynomial $W(\sum_\theta c_\theta T^{L\theta})$ has degree at most $aL$ and one-norm at most $a(SP)^a$. If $W(v')\ne0$ its resultant has log absolute value less than $\ln p$ by (2). It therefore suffices to prove that no nonzero signed word vanishes at $v'$.

At the embedding chosen above, take the first radical $\beta_0=\rho^{1/L}\exp(i\varphi/L)$. The entire grid of radicals $\beta_0\exp(2\pi i k/L)$ consists of conjugates since $f(T^L)$ is irreducible. The mean squared modulus of $v'$ over this grid is $\sum_\theta c_\theta^2\rho^{2\theta}$ by character orthogonality. If $\sum c_\theta^2\ge4$ it exceeds four, so some conjugate has modulus greater than two. No nonzero signed word can vanish there, by domination of its leading term.

For two or three terms all of modulus one, put $A_\theta=c_\theta\beta_0^{L\theta}$ and vary the angle continuously in $\sum A_\theta e^{iL\theta u}$. For two terms choose an angle aligning their phases, giving modulus at least $2\sqrt\rho$. For three, align the extreme frequencies. At all angles in one turn doing so, the relative middle phase has average zero by the finite geometric series, since its frequency difference from the smallest lies strictly between zero and the extreme difference. Some such angle therefore gives squared modulus at least $5\rho$. After factoring out a common rotating phase, every frequency lies in $[0,\eta L]$. Rounding the angle to the nearest grid point changes the modulus by at most $3\pi\eta\rho^{3/4}$. Choose $\eta$ so that this is less than $2\sqrt\rho-2$. The resulting conjugate again has modulus greater than two.

The remaining case is a single coefficient $\pm1$ at $\theta=i/m$. Write $\gamma=\beta^{L/m}$. Over $K$ it has degree $m$, by irreducibility at level $m$. Since $(i,m)=1$ and $\gamma^m=\alpha$, the fields $K(\gamma^i)$ and $K(\gamma)$ coincide by Bézout. A signed return at $\pm\gamma^i$ gives a signed return at $\gamma^i$ after changing alternate signs if necessary. Group its powers by exponent modulo $m$. Independence of the first $m$ powers of $\gamma^i$ over $K$ would force a nonzero signed word to vanish at $\alpha^i$. The chosen conjugate has modulus $\rho^i>2$ for all sufficiently large inputs, since $i\ge m/2\to\infty$. This excludes the last case and completes the simultaneous transfer.

## Enlarging the boxes on almost every prime of the dyad

Fix the source and its constants. On $X<p\le2X$ there are at most two values of $a$. For either value we can enumerate all the axes that could arise in the two constructions with at most $4^a$ choices, by specifying the denominator set $J\subseteq[1,a]$ and the subset of $[1,a]$ of numerators allowed to be coprime to $R$. Each such choice gives a set of axes by (1), including its conditions on the interval and on coprimality to the denominator. For the sieve retain only the choices with nonempty axes, $(L,b)=1$, and minimum denominator at least $\sqrt a$. Both proved constructions meet these conditions for sufficiently large $a$, since their axis denominators are comparable to $a$. The native arguments giving full dissociation use only these restrictions on the fractions and the fixed interval. They apply to every coefficient size. In particular no nonzero integer combination of the selected axes vanishes natively.

Let $S$ be the axis count in one such choice, so $1\le S\le a^2$. Fix a sufficiently large constant $C_2$ and let
```math
       Y=X\exp(-C_2a),\qquad
       P_J=\left\lfloor\frac{Y^{1/S}-1}{4}\right\rfloor .
```
For each nonzero coefficient vector with $|c_w|\le2P_J$, let $U(T)$ represent its integer sum on the selected axes, as in the preceding proof. Sieve out the primes dividing any of the nonzero resultants of $f(T^L)$ with $U(T)$, and also those with $W(U(T))$ for any nonzero signed word $W$ of width $a$. The first are nonzero by basis independence and the second by the native power tests, including the single-coordinate case. There are at most $(4P_J+1)^S\le Y$ vectors for each axis choice and at most $3^a$ words. The log absolute value of every resultant is $\exp(O(a))$ since $L\le\mathop{\mathrm{lcm}}(1,\ldots,a)=\exp(O(a))$, and the bound
```math
      dL\big(\ln(2a)+a\ln(2SP_J)\big)+aLH
```
suffices since $P_J\le X$, $S\le a^2$, and $\ln X\asymp2^a$. The constant in the $O(a)$ bound is independent of $C_2$. Consequently the sum of the log absolute values for all choices and all tests is at most $X\exp(-C_2a+O(a))=o(X)$ upon fixing $C_2$. Deleting its prime divisors above $X$ removes $o(X/\ln X)$ primes. At every remaining prime supporting the forced rows, taking differences of coefficient vectors proves box injectivity, and the word tests give full dissociation for every nonzero box point.

Uniformly in $S\le a^2$, the quantity $Y^{1/S}$ grows faster than every fixed power of $a$. Hence $(2P_J+1)^S\ge(1-o(1))2^{-S}Y$ even with the floors. As $X\ge p/2$, this implies the stated lower bound with $C_1>C_2$. In particular the coordinate side has logarithm $(1+o(1))(\ln p)/S$, while any proper box in the prime field has volume at most $p$.

## An almost injective larger box with a polylogarithmic loss

Fix $\xi>0$. In the all-row construction decrease $c'$ if necessary to give $L\le(\ln X)^{\xi/4}$. In the leaf construction $L=(\ln X)^{o(1)}$ already. For either construction the chosen axis sets are specified by the subset of primes through $a$ dividing $R$. This subset determines both coprimality tests with $R$, while the denominator interval, the steps, the $b$ and totient restrictions, and the numerator interval are fixed. Here choose **all** indices meeting the conditions in the construction, using specifically $j\equiv1\bmod b$ and the reciprocal-prime-divisor sum cutoff in selecting $j$. Thus on the dyad there are at most $4\cdot2^{\pi(a+1)}=(\ln X)^{o(1)}$ possible families, allowing both constructions and both widths. Empty choices can be discarded.

Put $V=X/(\ln X)^{1+\log_2 3+\xi}$. For a family with $S$ axes use $P'=\lfloor(V^{1/S}-1)/2\rfloor$. The box has $(1-o(1))V$ coefficient vectors, uniformly for $1\le S\le a^2$. At every nonzero coefficient vector exclude the prime divisors of the resultant of $U$, and of every signed word $W(U)$ of width $a$, as above. Each log absolute value is $O(aL(\ln(2aSP')+H))\le (\ln X)^{1+\xi/4+o(1)}$. There are at most $V(1+3^a)$ tests per family, and $3^a\ll(\ln X)^{\log_2 3}$. Summing gives $O(X(\ln X)^{-3\xi/4+o(1)})$ for the logarithm of the total product. Deleting its prime factors costs $o(X/\ln X)$ primes. Every nonzero coefficient vector in these larger boxes now gives a nonzero fully dissociated multiplier at the remaining primes that realize the family.

To estimate the image size, count ordered pairs of distinct coefficient vectors with equal image. For each pair, the difference polynomial has nonzero resultant with $f(T^L)$, by native basis independence. The same log bound applies, and it bounds the number of dyadic prime divisors after dividing by $\ln X$. Sum **with multiplicity over the pairs**, at most $V^2$ per family. The dyadic prime mean of the sum of collision counts across all realized families is at most
```math
         \frac{V^2(\ln X)^{1+\xi/4+o(1)}}{X}
                 = V(\ln X)^{-\log_2 3-3\xi/4+o(1)} .
```
If a family is not realized at a prime, give it collision count zero. The bound follows because each actual collision requires divisibility by its listed nonzero resultant. By Markov's inequality, outside a further $o(X/\ln X)$ primes the total collision count is at most $V/\sqrt{\ln X}$. Every coefficient vector with a repeated image is the first component of at least one such ordered pair. Hence at least $(1-o(1))V$ vectors have pairwise different images and every nonzero vector in the whole box satisfies the power test. The positive-proportion family from the strict failure survives both deletions. Since $X\ge p/2$, the stated image lower bound follows.
