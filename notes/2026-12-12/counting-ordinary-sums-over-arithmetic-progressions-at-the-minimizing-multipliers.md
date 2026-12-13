# Counting ordinary sums over arithmetic progressions at the minimizing multipliers

Let $n$ denote the original word width. At the deterministic minimizing prime and multiplier $(p_n,x_n)$, take all nonempty arithmetic progressions of sites in $`\{0,\ldots,n-1\}`$, allowing arbitrary starts, lengths and positive steps. Write $A_n$ for the number of these site sets and $V_n$ for the number of distinct values of their ordinary sums. If the native mark has degree $d\le\log n$, then
```math
                   0\le A_n-V_n\ll nK\log(2K),\qquad A_n=n+\sum_{q=1}^{n-1}\sum_{1\le j\le(n-1)/q}(n-jq).
                                                                          \tag{1}
```
Here $K=C d/H$, $H>0$ is the log Mahler measure of the native mark and $C$ is absolute. Every progression participating in a genuine equality has span at most $K$. Dobrowolski gives $K\ll d(\log(2d)/\log\log(3d))^3$. In particular $V_n\sim n^2\log n/2$ unconditionally, including along any subsequence where the unrestricted binary growth tends to zero after division of its logarithm by $n$. This count tracks one prescribed family of subsets and is polynomial in $n$. [Construction and exact lifting of the minimizing prime-field partition](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md)

## Recovering the highest occupied site

The native lift $\alpha$ supplied by this construction is a nontorsion algebraic unit with degree $d\le\log n$. All equalities of binary words through width $n$ lift. Take a conjugate of modulus $R>1$ and an integer $Q\ge1$ for which
```math
               (R^Q-1)^{-1}<(R-1)/(R+1).
```
All ordinary words whose successive occupied sites differ by at least $Q$ have distinct native sums. In fact a word with highest site $t$ has modulus at this conjugate in
```math
 R^t[1-v,1+v],\qquad v=(R^Q-1)^{-1}.
```
The earlier sites after normalizing by the highest power have total magnitude at most $v$. Intervals belonging to different $t$ are disjoint since $1+v<R(1-v)$. The empty word is recognized by zero. Subtracting the highest term and repeating recovers every bit.

The house bound permits $\log R\ge(\log 2)/(4d)$; hence $Q\le C d\log(2d)$ is possible for an absolute $C$. For example choose $R^Q>4+4/(R-1)$ and use $R-1\ge\log R$. The number of progressions of length at least two with step $q$ is $\sum_{j=1}^{\lfloor(n-1)/q\rfloor}(n-jq)=n^2/(2q)+O(n)$ for $1\le q<n$, uniformly. Different such progressions are different masks, since their first two sites recover the step. Summing over $q$ gives $n^2\log n/2+O(n^2)$ masks, and discarding all steps less than $Q$ removes $O(n^2\log(2Q))$. All remaining masks are mutually distinguished by the preceding recovery, and their exact partition transfers. This already gives the leading asymptotic. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

At the same marks there are at least $\binom{n-(Q-1)(m-1)}m$ distinct ordinary sums using exactly $m\ge1$ positions whenever the upper binomial parameter is at least $m$. Indeed subtracting $(j-1)(Q-1)$ from the $`j`$th selected position in increasing order counts the separated masks. In particular a proportion tending to one of the $m$-element masks can be distinguished simultaneously whenever $m^2d\log(2d)=o(n)$: the probability that a uniformly sampled mask contains a pair within distance $Q-1$ is $O(m^2Q/n)$ by counting pairs.

## Where two progressions can collide at any one slow prime

Take $n=\lfloor\log_2p\rfloor$ and suppose the order of $x$ is at least $\kappa n$. Write $u=n^{-1}\log|S_n(x)|$. There are positive constants $c_\kappa,C_\kappa$ such that at every sufficiently large prime with $u<c_\kappa$, two distinct site progressions having the same value at $x$ have exactly the same center and two distinct spans $W_1,W_2$ satisfying
```math
  |W_1-W_2|\le C_\kappa n u^2
     \sqrt{\frac{\log\log(3/u)}{\log(2/u)}} .                            \tag{2}
```
The span is the difference of the last and first sites. For a singleton write its length as one and take its step to be one.

Use the native nontorsion unit $\alpha$ with $H=\log M(\alpha)\ll_\kappa u$ and $d\ll_\kappa n u\sqrt{\log\log(3/u)}/\log^{3/2}(2/u)$ provided by the every-prime inverse bound. For sufficiently small $u$ its minimal polynomial is reciprocal by Smyth's theorem. All the progression equalities lift simultaneously. Indeed write $V_i(T)=T^{a_i}(1-T^{L_i q_i})/(1-T^{q_i})$, with $W_i=(L_i-1)q_i$. The polynomial $(1-T^{q_1})(1-T^{q_2})(V_1-V_2)$ has coefficient sum in absolute value at most eight and degree at most $3n$. Its native nonzero value would have absolute norm divisible by $p$ with logarithm at most $d\log8+3nH<\log p$. The denominators are nonzero at $\alpha$. Every $V_i(\alpha)$ is nonzero. Since $V_i(\alpha^{-1})=\alpha^{-2a_i-W_i}V_i(\alpha)$, conjugation by inversion of $\alpha$ gives $2a_1+W_1=2a_2+W_2$ by nontorsion. [Observed degree and measure bound](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

If the spans are equal, the starts are equal. For positive common span $W$, clearing the two denominators then gives $(\alpha^{q_1}-\alpha^{q_2})(1-\alpha^W)=0$. Hence the steps coincide; the masks agree. Span zero is immediate. For $W_1>W_2$ center equality gives the positive integer $g=(W_1-W_2)/2$. After removing a common shift the native marked unit satisfies $F(\alpha)=0$ for
```math
    F(T)=A_1(T)-T^g A_2(T),\qquad A_i(T)=\sum_{j=0}^{L_i-1}T^{j q_i}.
```
$F$ is monic, has degree $W_1$, and equals its reversal, since $W_1=2g+W_2$. On the circle $T=e^{-t+i\theta}$ for $t>0$, the mean of $\log|A_1(T)|$ is zero by the geometric formula. The ratio satisfies
```math
      |A_2(T)/A_1(T)|\le
          \frac4{|1-T^{q_2}|\,|1-T^{L_1q_1}|}.
```
The circle mean of its one-fourth power is at most $2\sqrt2<3$ by Cauchy–Schwarz: each denominator has mean reciprocal square root at most two, uniformly in $t$, by $|1-\rho e^{i\theta}|\ge|\sin\theta|$. The radial Jensen bound for the marked factor $P$ is therefore $J_P(t)\le\min(H,12e^{-gt/4})$, using $\log(1+y)\le4y^{1/4}$. Integrating and using the quadratic conjugate bound gives
```math
            g(1-3H)_+^2\le80d H(1+\log^+(12/H)).
```
Monotonicity allows the upper estimates for $H,d$ to be inserted, giving (2). [Radial Jensen argument for a particular factor](the-angular-tail-of-a-binary-relation-with-an-end-gap.md#passing-from-the-factor-to-the-integral)

## Bounding the entire span of every colliding progression

At all sufficiently large minimizing marks the native unit is reciprocal, with a fixed log-measure cap $H\le h_0<1/3$. Indeed the short prefix of width $w\to\infty$ has normalized log support at most $(\log2)/4$. The native atom estimate gives a lower bound of $(1-e^{-2H})/2$ for this same exponent: with $v=\sqrt{1-e^{-2H}}$ the stronger estimate is $v\mathop{\mathrm{arctanh}}v+\tfrac12\log(1-v^2)$, whose derivative in $v$ is at least $v$. At $H=\log(13/10)$ the weaker bound is $69/338>(\log2)/4$. Hence $H<\log(13/10)<1/3$, and Smyth's lower bound for nonreciprocal units exceeds $\log(13/10)$. [Short prefix and native lift](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width) · [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

For any two different native progressions with equal sum we may use the preceding center equality and the same native Jensen estimate, because these steps used only reciprocity and the equality itself. It follows that $W_1=W_2+2g$ with $1\le g\ll d$, since $(1-3h_0)^2>0$ and $H(1+\log^+(12/H))$ is bounded on this range. Take any conjugate $y$ of the reciprocal nontorsion unit. The exact centered equation gives
```math
   B=1-y^{q_2}-y^g+y^{g+q_1}
     =y^{W_1+q_1}(1-y^{q_2})-y^{W_2+q_2+g}(1-y^{q_1}).
```
We use the elementary norm bound for a gap in this relation. If a polynomial of coefficient sum in absolute value at most eight vanishes at the unit $y$, and a nonvanishing prefix ends at degree $a$ with the remaining exponents at least $b>a$, then $(b-a)H\le d\log8$. Indeed the sum of the upper block divided by $y^b$ is a nonzero algebraic integer. At any conjugate of modulus at most one its magnitude is at most eight, using the upper block. At an expanding conjugate use the equal negative lower block to get at most eight times $|y|^{a-b}$ at that place. Its norm has absolute value at least one. [Norm proof of the gap estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-a-gap-in-a-modular-power-relation-forces.md#pointwise-bounds-at-every-prime)

Put $C_0=d\log8/H$, $q_s=\min(q_1,q_2)$ and $q_L=\max(q_1,q_2)$. Three nonvanishing prefixes control the two steps and the whole span.

1. The terms $1-y^g$ have nonzero sum, and all other exponents are at least $q_s$. It follows that $q_s\le g+C_0$, with the case $q_s\le g$ immediate.
2. If $q_L=q_1$, remove $y^{g+q_1}$ from $B$; otherwise remove $-y^{q_2}$. The remaining trinomial $B_0$ has degree at most $g+q_s$ and is nonzero. For $1-y^{q_s}-y^g=0$, inversion gives $y^{q_s+g}=y^{q_s}+y^g=1$. For $1-y^g+y^{g+q_s}=0$, inversion gives $y^g=y^{q_s}$; if $g=q_s$ then $y^g$ must be a sixth root of unity. Each alternative contradicts nontorsion. All remaining terms in the full relation have exponent at least $q_L-2g$: the other terms outside $B$ have exponent at least $W_2=W_1-2g$ and $W_1\ge q_L$ unless $q_L=1$. Hence $q_L\le3g+q_s+C_0$.
3. The full $B$ is nonzero as well. If it vanished, both of its displayed expressions would vanish. Substituting $1-y^{q_2}=y^g(1-y^{q_1})$ into the second would give $q_2=q_1+2g$, hence $(1-y^g)(1+y^{q_1+g})=0$, which is impossible. The terms of $B$ have exponents at most $g+q_L$ and the other terms have exponents at least $W_2$. This gives $W_2\le g+q_L+C_0$.

Together these bounds give $W_1\le7g+3C_0$. At the minimizing marks $g\ll d$ and $0<H<h_0$, so $W_1,W_2\ll d/H$. All pairs there lift. Progressions of span at most $K$ give at most $n(1+\sum_{q\le K}\lfloor K/q\rfloor)=O(nK\log(2K))$ masks, proving (1). The same span bound holds at every prime in the small-$`u`$ regime of (2), with its observed native degree and measure. [Dobrowolski's measure bound in terms of degree](https://doi.org/10.4064/aa-34-4-391-401)

There are arbitrarily long exact equalities if the unit is allowed to be nonreciprocal. For the golden ratio $\phi$ one has $1+\phi=\phi^2$ and therefore $\sum_{i=0}^{2L-1}\phi^i=\phi^2\sum_{i=0}^{L-1}\phi^{2i}$ at every $L\ge1$.

## The exact progression count for Lehmer's degree-ten number

Let $\beta$ be the degree-ten Salem number of Lehmer's polynomial $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Let $V_n(\beta)$ count its distinct nonempty progression values. For all $n\ge56$,
```math
                   V_n(\beta)= A_n-17n+445 .
```
The result holds at every reducing prime with $n=\lfloor\log_2 p\rfloor$ for all sufficiently large $p$, by the native norm comparison below. [Polynomial, degree, and Salem property](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3)

Here the positive real conjugate gives a sharper elementary bound for $g$. At this embedding $A_1(\beta)\ge\beta^{W_1}$ and $A_2(\beta)<\beta^{W_2}/(1-1/\beta)$. Thus $\beta^g<(1-1/\beta)^{-1}$. The value $P(7/6)=-13481789/60466176$ gives $\beta>7/6$ and $H=\log\beta>1/7$. Consequently $g<7\log 7<14$ and $C_0<70\log8<147$. The bound $W_1\le7g+3C_0$ makes it enough to enumerate spans through $540$.

For each parity of the span, align all progression centers at one common position and sum their powers in $\mathbb Z[T]/P$. List distinct masks by increasing span. Within the same span distinct steps always have different values, as proved above. The larger spans of all repeated values, with multiplicities, are
```math
        12,12,14,16,16,18,20,20,21,28,28,30,35,36,38,45,56 .
```
For each repeated shape of span $W$ in the fixed-center list, there are exactly $(n-W)_+$ translated masks to discard at width $n$. The shorter shape with the same center and value lies inside the discarded mask's interval and so is available at every such translation. No equalities connect different centers. Summing the 17 losses gives the formula since their spans sum to 445. The calculation uses exact integer power-basis coordinates throughout. [Reproduce the span enumeration and compare the finite-width counts](verify_lehmer_progression_collisions.py)

## The exact rate for words with a minimum spacing at a fixed Salem number

Let $1<\beta<2$ be any Salem or Pisot number and $Q\ge1$. Put $\lambda_Q>1$ for the unique root of $\lambda_Q^{Q-1}(\lambda_Q-1)=1$. If $S_{n,Q}(\beta)$ uses only binary words with spacing at least $Q$ between successive selected sites, then
```math
     \lim_{n\to\infty}\frac1n\log |S_{n,Q}(\beta)|
                     =\min(\log\beta,\log\lambda_Q).                     \tag{3}
```
The same formula holds along every sequence of primes and reducing roots of the minimal polynomial of $\beta$, with $n=\lfloor\log_2p\rfloor$. The exact threshold for injectivity at every width is $\beta\ge\lambda_Q$.

To see the upper bounds, the number $b_n$ of allowed words satisfies $b_n=b_{n-1}+b_{n-Q}$ for $n\ge Q$ by classifying the first bit, so $c_Q\lambda_Q^n\le b_n\le C_Q\lambda_Q^n$ by induction, including $Q=1$. The set of all binary values at $\beta$ has size $O_\beta(n^{d-1}\beta^n)$ in degree $d$. In the Minkowski embedding of $\mathbb Z[\beta]$ the expanding real coordinate is bounded by $O_\beta(\beta^n)$ and all other coordinates are bounded by $n$. Count disjoint translates of a fixed bounded fundamental cell using the volume of the enlarged box.

If $\beta\ge\lambda_Q$, a word with highest site $t$ has value at least $\beta^t$. Any finite word with highest site at most $t-1$ has value strictly less than $\beta^{t-1}/(1-\beta^{-Q})\le\beta^t$. Subtract the recovered bit as above. If $\beta\le\lambda_Q$, the interval $I=[0,(1-\beta^{-Q})^{-1}]$ is covered by its two images $I/\beta$ and $1+I/\beta^Q$, since $(1-\beta^{-Q})^{-1}/\beta\ge1$. Iterating the cover produces an expansion in the digits zero and one, with each one followed by at least $Q-1$ zeroes. Take just the first $n$ positions. The remaining tail has modulus at most $\beta^{-n}|I|$, since any suffix still obeys the spacing constraint. It follows by interval length that these prefixes have at least $\beta^n$ distinct values. Reversing powers by the common normalization $\beta^{n-1}$ preserves their count. These two cases prove (3). For $\beta<\lambda_Q$ the number of masks eventually exceeds the native polynomial upper bound, proving the converse on injectivity.

Finally, a signed difference of width $n$ at $\beta$ has absolute norm at most $O_\beta(\beta^n n^{d-1})$. Since $\beta<2$ and the field is fixed, this is less than $p$ whenever $n=\lfloor\log_2p\rfloor$ and $p$ is sufficiently large. All signed equalities lift at every such reducing root by norm divisibility. This transfers the entire spacing-constrained partition, without any choice of a favorable prime subsequence.
