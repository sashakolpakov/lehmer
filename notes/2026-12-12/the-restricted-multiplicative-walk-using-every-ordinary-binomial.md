# The restricted multiplicative walk using every ordinary binomial

Let $n=\lfloor\log_2p\rfloor$, $`A=S_n(x)\setminus\{0\}`$, where $S_n(x)$ consists of the subset sums of $1,x,\ldots,x^{n-1}$. Put $u_j=1+x^j$ for $1\le j<n$ and assume $`\mathop{\mathrm{ord}}(x)>2n`$. On the multiplicative group of the prime field let $T_u$ denote translation by multiplication by $u$, and $\Pi_A$ restriction to $A$, extended by zero. The symmetric walk and the forward averaging operator are
```math
       P=(Q+Q^*)/2,\qquad Q=(n-1)^{-1}\sum_{j=1}^{n-1}T_{u_j},
       \qquad \rho=\|\Pi_A P\Pi_A\| .
```
All norms are on counting-measure $\ell^2$. With absolute positive constants the following bounds hold.

- At every sufficiently large prime and every multiplier of order greater than $2n$, $\rho\ge c\sqrt{\log\log n/n}$.
- At every sufficiently large prescribed minimizing mark, $`\rho\le\|Q\Pi_A\|\le C\sqrt{\log n/n}`$. Here take the direction convention $T_u f(t)=f(t/u)$.
- At every fixed Salem number $1<\beta<\sqrt2$ and every sufficiently large degree-one reduction at natural binary width, $\rho\asymp_\beta\sqrt{\log n/n}$. The same estimate holds natively on $\mathbb Q(\beta)^\times$.

In particular the squared forward norm, the top eigenvalue of the ratio walk $`\Pi_A Q^*Q\Pi_A`$, is of order $\log n/n$ at those Salem sources. The forward operator allows the intermediate target to lie anywhere in the group. The upper bound on this norm also gives $|\bigcup_j u_j E|\gg(n/\log n)|E|$ for every nonempty $E\subset A$ at the prescribed minimizing marks, by applying Cauchy–Schwarz to $Q1_E$.

## Upper bound by charging all incoming edges to one algebraic integer

At a minimizing mark the lift $\alpha$ has degree $d\le\log n$ and log measure $H<\log(13/10)$. All ordinary equalities are faithful at the prime. More generally every tagged target $t=u_j a$ with $a\in A$ has a unique native value $W_t=(1+\alpha^j)W_a$, independent of its representation. Indeed differences of two such representations have absolute norm at most $(4n)^d\exp(2nH)<p$ if nonzero. Each $W_t$ is a nonzero algebraic integer with $\log|N W_t|\le2nH+d\log(2n)$. [Minimizing marks and the height cap](counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md) · [Full labeled ordinary partition](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

Delete the labels $j<\sqrt n$ and at most $d(d+1)$ exceptional ramification indices. Write $J$ for the remainder. For each $j\in J$ the primitive ideal part of $\Phi_{2j}(\alpha)$ has log norm at least $(1-o(1))H\varphi(2j)$ uniformly. All these ideals divide $(1+\alpha^j)$, and they have disjoint support at different indices. Thus every nonzero target satisfies
```math
          \sum_{\substack{j\in J\\t/u_j\in A}}\varphi(2j)\le 3n .
```
Here $H\gg1/d$ ensures $d\log(2n)=o(nH)$. The same proof works at a fixed source of measure below $\sqrt2$ at all sufficiently large reducing primes. [Uniform primitive ideal estimate](how-many-binomial-masks-share-one-rescaling-of-the-ordinary-word.md#primitive-ideals-charge-each-optional-index-to-an-ordinary-output)

For functions $f$ supported on $A$ and arbitrary $g$, apply Cauchy–Schwarz to the directed edges with weight $\varphi(2j)$ on their target side. It gives
```math
 \sum_{j\in J}\sum_{a\in A}|f(a)g(u_j a)|
 \le \left(\sum_{j\in J}\frac{1}{\varphi(2j)}\right)^{1/2}
       \|f\|_2\,(3n)^{1/2}\|g\|_2 .
```
The reciprocal sum is $O(\log n)$ by dyadic summation, since $\sum_{j<2r}(j/\varphi(j))^2\ll r$. The omitted translations have combined norm $O(\sqrt n+d^2)$. Division by $n-1$ bounds $`\|Q\Pi_A\|`$, and $`\|\Pi_A P\Pi_A\|\le\|Q\Pi_A\|`$. The entries of the symmetric matrix are nonnegative, so its norm equals its largest eigenvalue. [Totient moment bound](how-many-binomial-masks-share-one-rescaling-of-the-ordinary-word.md#counting-the-conditional-choices-in-a-band)

There is in fact linear set expansion on a fixed interval of indices. Let $I_n$ consist of the indices $n/2le jle 2n/3$ in $J$ with $\varphi(2j)ge c_1n$. For $c_1>0$ sufficiently small the totient moment bound above gives $|I_n|gg n$. The weighted target estimate bounds the number of arrivals from this packet at any one residue by $3/c_1$. Counting its edges therefore gives, simultaneously for all $Esubset A$,
```math
          left|\bigcup_{jin I_n}(1+x^j)E
ight|gg n |E|.
```
In particular choose $E=S_{lfloor n/3
floor}(x)setminus{0}$. The two shifted copies of every such word are disjoint and fit inside the full width, so the last union now consists entirely of ordinary endpoints. This gives $|S_n(x)|gg n (|S_{lfloor n/3
floor}(x)|-1)$ at the original minimizing mark.

## A test function supported on ordinary words at every multiplier

Let $I$ be the integers between $\lceil n/\log n\rceil$ and $\lfloor n/4\rfloor$. Choose a random subset $B$ of $I$ by independent inclusion with probabilities $q_j=b n/(j^2\log\log n)$, with $b=1/100$. Its expected total degree $D_B=\sum_{i\in B} i$ is at most $2bn$. Also $\sum q_j=O(\log n/\log\log n)$ and $q_{\max}=n^{-1+o(1)}$.

Call a mask good when $D_B<n$ and its indices have distinct integer subset sums. Its polynomial $V_B(X)=\prod_{i\in B}(1+X^i)$ is then an ordinary binary word. For each $j\in I$, sample the remaining sites, obtaining $B_0$, with $j$ absent. Uniformly in $j$, with probability at least $1/2$ both $B_0$ and $`B_0\cup\{j\}`$ are good. The degree condition follows by Markov's inequality and $j\le n/4$. For dissociation, a nontrivial signed relation among the sites of $`B_0\cup\{j\}`$ must use at least one sampled site $i$. Specify the coefficient of the forced site, the sign of $i$, and all remaining signed sites. The equation then determines $i$ uniquely. Summing the probabilities of these choices bounds the chance of any relation by
```math
        6q_{\max}\prod_{k\in I}(1+2q_k)=n^{-1+o(1)} .
```
Terms that repeat the distinguished site are omitted in this count.

Push the independent mask probability, restricted to good masks, onto their values $V_B(x)$; write $\mu$ for this subprobability and take $f(t)=\sqrt{\mu(t)}$. Each factor is nonzero, so $f$ is supported on $A$ and $`\|f\|_2^2\le1`$. For each $j$, group the pairs $`B_0,B_0\cup\{j\}`$ by the value of the first mask. Cauchy–Schwarz within a group shows that
```math
 \langle f,T_{u_j} f\rangle
 \ge \sum_{B_0:\ {\rm both\ masks\ good}}\sqrt{\Pr(B_0)\Pr(B_0\cup\{j\})}
 \ge \tfrac12\sqrt{q_j(1-q_j)} .
```
In the sum the probabilities are for the full independent law, with the bit $j$ set as indicated. The map from first masks to second masks is injective, even when their evaluations coincide. The Rayleigh quotient of the symmetric walk thus costs no injectivity hypothesis on $x$. Finally $\sum_{j\in I}j^{-1}\asymp\log\log n$, so summing the displayed bound and dividing by $n-1$ proves the lower bound.

## The matching lower scale at every fixed small Salem number

Let $\beta$ be a fixed Salem number as above. There is a set $G$ of positive natural density such that $|1+\zeta^j|<1/2$ for every neutral conjugate $\zeta$ and each $j\in G$. The neutral angles equidistribute jointly. Indeed a root-of-unity multiplicative relation among one conjugate of each neutral pair would give a nonzero power of $\beta$ in absolute value after a conjugating automorphism sends a selected conjugate with nonzero exponent to $\beta$. [Equidistribution at a fixed Salem number](how-many-products-of-two-term-sums-are-ordinary-before-reduction.md#sharpness-for-a-fixed-small-salem-number)

Take $I=G\cap[\sqrt n,n/4]$ and now use $q_j=b n/(j^2\log n)$. Every mask on these indices with $D_B<n$ has an ordinary representative of width $n$ at $\beta$. For the empty mask this is immediate. The others have $D_B\ge\sqrt n$. At both real embeddings the normalized readings, respectively $V_B(\beta)/\beta^{D_B}$ and $V_B(\beta^{-1})$, equal $\prod_{j\in B}(1+\beta^{-j})=1+o_\beta(1)$, uniformly. The neutral moduli are at most one. The fixed-source interior representation on the exponent interval $[0,D_B]$ therefore provides the representative. It reduces to an ordinary word at every reducing prime. For these primes all the factors stay nonzero at large $n$, since each nonzero norm of $1+\beta^j$ is at most $2^d\beta^n<p$. [Interior representation on an exponent interval](which-ordinary-salem-sums-have-ordinary-binary-powers.md#representing-the-powers-and-their-products)

With these masks use the same subprobability test, keeping every mask of degree below $n$. Now $\mathbb E[D_B]\le 2bn$, so the simultaneous degree test still has probability at least $1/2$ for every $j\in I$. Positive density gives $\sum_{j\in I}1/j\gg_\beta\log n$ by partial summation. Hence $\sum_{j\in I}\sqrt{q_j}\gg_\beta\sqrt{n\log n}$. This proves the lower estimate both natively and after reduction. For the upper estimate the fixed degree and $2\log\beta<\log2$ give the full tagged-target transfer used above. The resulting decay holds at fixed Salem sources with positive ordinary growth exponent, so the eigenvalue estimate alone leaves the uniform ordinary growth question open.
