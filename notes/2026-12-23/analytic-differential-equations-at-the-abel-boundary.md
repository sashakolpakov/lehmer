# Analytic differential equations at the Abel boundary

Let $`\mathcal M(z)=\sum_{k\ge0} M_k z^k`$ be the [generating function of the finite energy maxima](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#one-finite-statistic). Every left derivative at one exists. Write

~~~math
       A_j=\frac{\mathcal M^{(j)}(1)}{j!},\qquad
       T(t)=\sum_{j\ge0} A_j t^j
~~~

as a formal power series, with no convergence assumption.

**Theorem.** Uniform exponential growth of the ordinary subset sums in the prime cycles is equivalent to the existence of a finite $b\ge0$ and a nonzero complex analytic germ $F$ about $`(0,A_0,1!A_1,\ldots,b!A_b)`$ such that

~~~math
            F(t,T(t),T'(t),\ldots,T^{(b)}(t))=0                       \tag{1}
~~~

formally. In particular a polynomial differential equation on the open unit disk, even a nonlinear one singular at $z=1$, would suffice. An identity near one on the real interval to its left passes to (1) by smoothness. Only the equation must be analytic in its arguments. No implicit function hypothesis or nonsingular leading term is needed.

Indeed under growth the [radius formula (7)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#a-dyadic-criterion-for-the-positive-gap) gives convergence of $T$ in a neighborhood of zero, so $`Y_0-T(t)`$ works. The content is the converse. Under failure the [successive-ratio estimates (10)–(11)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#derivatives-at-one-and-polynomial-recurrences) give

~~~math
        R_j=A_{j+1}/A_j \ \text{nondecreasing},\qquad
        R_j\to\infty,\qquad R_j=j^{o(1)}.                             \tag{2}
~~~

We prove directly that **every** series with positive coefficients satisfying (2) violates every relation (1). This includes analytic dependence on the derivatives, beyond polynomial dependence.

## A subsequence for products of coefficients

Choose arbitrarily large record indices $N$ of $`R_i\exp(1/\sqrt i)`$ for $i\ge1$. Such indices exist since $`R_i\to\infty`$. Write $`r=R_N`$ and

~~~math
                      f_i=A_i/(A_0 r^i).
~~~

For $1\le l\le N$, we have $`R_l/r\le\exp(1/\sqrt N-1/\sqrt l)`$. Thus for $0\le i\le N$,

~~~math
            f_i\le C e^{-\sqrt i},\qquad
                  f_{2N}\ge f_N .                                    \tag{3}
~~~

For the first estimate multiply the inequalities, using $`R_0\le r`$ and $`\sum_{l=1}^{i-1} l^{-1/2}\ge2(\sqrt i-1)`$. For the second, all ratios beyond $N$ are at least $r$. For each fixed $h\ge0$ the same argument starting at $l=h$ gives

~~~math
                A_i r^{h-i}\le C_h e^{-\sqrt i}
                                  \qquad(h\le i\le N).               \tag{4}
~~~

Also $`f_0=1`$ and $`f_i`$ is log convex. In particular if $`1\le i_1,\ldots,i_s\le N`$ and their sum is $2N$, then

~~~math
                      \prod_{l=1}^s f_{i_l}\le f_N^2 .                \tag{5}
~~~

This follows by bounding $`\ln f_i`$ by the chord from $0$ to $N$.

## Expanding an analytic relation

Suppose (1) holds and minimize $b$ among all nonzero analytic relations. We can arrange that

~~~math
              L_b(t)=F_{Y_b}(t,T,\ldots,T^{(b)})\ne0
~~~

formally, where $`Y_a`$ is the variable for derivative $a$. Indeed if every derivative in $`Y_b`$ vanished after substitution, formal Taylor expansion in that variable would give the zero series even with $`Y_b`$ left free about its constant term. Comparing its powers yields a nonzero analytic relation of lower order from a nonzero coefficient germ of $F$, impossible also for $b=0$ since a nonzero analytic germ in $t$ cannot have zero Taylor series. Otherwise differentiate $F$ in $`Y_b`$ up to just before the first nonvanishing derivative. Write $`L_a`$ for the other substituted partial derivatives as well and put $`v=\mathop{\mathrm{ord}}_0 L_b`$.

Expand $F$ at the indicated point in the variables $t$ and $`U_a=T^{(a)}-a!A_a`$ for $0\le a\le b$. Every input series has zero constant coefficient. By (2) the coefficients of positive index $i$ of all these inputs are bounded by

~~~math
                          C(i+1)^B A_i                              \tag{6}
~~~

for some fixed $B,C$, since the shift in $`A_i`$ is bounded. Consider the coefficient of index $j=2N$ in the expansion.

### Products with every input index at most N

After division by $r^j$, each factor at index $i$ is bounded by $`C'(i+1)^B f_i`$. Split each $`f_i`$ into $`f_i^{2/3}f_i^{1/3}`$. By (5) the first factors together give at most $`f_N^{4/3}`$. Moreover

~~~math
             \sum_{i=1}^N C'(i+1)^B f_i^{1/3}=o(1)
~~~

by (3) and dominated convergence, since each fixed positive $i$ has $`f_i\to0`$. Substitution of this sum for each variable in the absolute Taylor majorant of $F$ is therefore bounded. Restoring $r^j$, the entire contribution from these products is at most

~~~math
             O(r^j f_N^{4/3})=O(A_j f_N^{1/3})
                              =o(A_j j^{-D})                         \tag{7}
~~~

for every fixed $D>0$, by (3). This step permits an infinite analytic expansion in the inputs.

### Products with one input index above N

At most one index can exceed $N$. Marking its factor in the Taylor expansion counts exactly these terms, with no overcount, since the other indices sum to less than $N$. The input $t$ cannot supply this large index. The contribution is therefore exactly

~~~math
          \sum_{a=0}^b\sum_{0\le u\lt N}
                 ([t^u]L_a)\frac{(j-u+a)!}{(j-u)!} A_{j-u+a}.          \tag{8}
~~~

For each $a$ we claim

~~~math
                \sum_{v\lt u\lt N}|[t^u]L_a| r^{-u}=O(r^{-v-1}).             \tag{9}
~~~

Indeed truncate each input at degree $N$. This preserves the coefficients in question. In the absolute coefficient norm at $1/r$, the tail of each truncated input above degree $v$ is $O(r^{-v-1})$ by (4) with $h=v+1$ and (6). The norms of all inputs tend to zero. Replacing them by their degree-$`v`$ parts changes the composition with $`F_{Y_a}`$ by $O(r^{-v-1})$ in this norm, by telescoping products in the absolutely convergent Taylor series and bounding its differentiated majorant. The new composition is a fixed analytic series, whose tail above degree $v$ also has norm $O(r^{-v-1})$. This proves (9).

For $u>v$ in (8), the ratio $`A_{j-u+a}/A_{j-v+b}`$ is at most $r^{v-u}$ since all intervening ratios have index at least $N$ and $a\le b$. Thus these terms cost $O(1/r)$ after division by $`j^b A_{j-v+b}`$, by (9). For $u\le v$ and $`a<b`$ the normalized terms are $O(j^{-1+o(1)})$ by (2) with fixed shifts. For $a=b$ and $`u<v`$ the coefficients of $`L_b`$ vanish by definition. The remaining term is asymptotic to

~~~math
                           ([t^v]L_b)j^b A_{j-v+b}.
~~~

Its coefficient is nonzero. By (2), $`A_{j-v+b}/A_j=j^{o(1)}`$, so (7) cannot cancel this term. We obtain a nonzero coefficient along all sufficiently large record indices, contradicting (1).

The proof gives an obstruction to a differential equation if growth fails. Finding an equation by an independent argument, or establishing the required growth directly, remains open.

## Equations coupling several powers of the argument

Under failure, even the following larger family has **no nonzero analytic relation** in the indicated variables and $z$ at $z=1$,

~~~math
                   \mathcal M^{(a)}(z^m),
                     \qquad m\in\mathbb Z_{\ge1},\quad a\ge0.          \tag{10}
~~~

Use any finite set of distinct pairs $(m,a)$ and take Taylor series from the left. The derivative is taken before substitution. Derivatives of the composed functions can equivalently be used throughout, by an invertible triangular change of variables with analytic coefficients near one.

Suppose there were such a relation. Order the pairs first by $m$, then by $a$. Minimize the largest pair $`(m_*,b)`$ used by a nonzero relation. We can restrict to the given finite set of pairs. The same formal Taylor argument as before makes the substituted partial derivative in this last variable nonzero. Change coordinates to $`t=z^{m_*}-1`$ by the branch with $z=1$ at $t=0$. The inputs with $`m=m_*`$ are exactly $T^{(a)}(t)$. The others are

~~~math
                 T^{(a)}\big((1+t)^\lambda-1\big),
                          \qquad \lambda=m/m_*<1 .
~~~

For each of these latter inputs its coefficient at index $i$ is bounded by

~~~math
                    C(i+1)^B A_i \eta^i                               \tag{11}
~~~

for some $`\eta<1`$. Indeed choose $`\lambda<\eta<1`$ and fix $\delta>0$ so small that $`|(1+t)^\lambda-1|\le\eta\delta`$ on $`|t|=\delta`$. The inner series has zero constant term. Cauchy's estimate on its individual powers and the bound for the derivative coefficients give

~~~math
   \left|[t^i]T^{(a)}\big((1+t)^\lambda-1\big)\right|
        \le C\delta^{-i}\sum_{k=0}^i (k+1)^B A_k (\eta\delta)^k.
~~~

The ratios of successive summands tend to infinity. Thus the sum is at most a fixed multiple of its last summand, proving (11).

All the inputs still obey (6), so (7) and the proof of (9) hold unchanged. An index larger than $N$ assigned to one of the extra variables costs an additional factor at most $\eta^N$. Explicitly, with $L$ the substituted partial derivative in that variable, the corresponding sum is bounded by

~~~math
       C(j+1)^B\eta^N A_j\sum_{u\lt N}|[t^u]L|r^{-u}
                      =O\big((j+1)^B\eta^N A_j\big).
~~~

Here $`A_{j-u}\le A_j r^{-u}`$ and the final sum is bounded by the absolute Taylor majorant on inputs truncated at $N$ as in (9). This estimate holds even for extra variables with derivative order above $b$. Only the inputs from $`m_*`$ can contribute the leading term. Their comparison in (8) gives exactly the same contradiction.

## What a modular description would need to supply

For example, a single nontrivial polynomial identity among $\mathcal M(z),\mathcal M(z^2),\mathcal M(z^3)$ over $\mathbb C(z)$ would suffice. More generally, it would suffice to place $\mathcal M$ in a differential field of finite transcendence degree over $\mathbb C(z)$ on any open subset of the disk. In such a field finitely many successive derivatives must be algebraically dependent. Clearing denominators gives a polynomial differential identity extending across the disk by holomorphy. The auxiliary functions need no regularity at one.

This includes a rational expression in $z$ and the classical Eisenstein series $`E_2,E_4,E_6`$ in the nome $z$. The [Ramanujan equations](https://arxiv.org/pdf/1907.08558#page=40) close this field under $`z\,d/dz`$. The argument also permits algebraic extensions since differentiation extends to them in characteristic zero. These are sufficient conditions. No such expression or functional equation for the energy maxima is established here.
