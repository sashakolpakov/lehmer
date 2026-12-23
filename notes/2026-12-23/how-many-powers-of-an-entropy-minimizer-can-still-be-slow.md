# How many powers of an entropy minimizer can still be slow?

## A uniform estimate at the original prime

Use all odd $N$-bit primes and all multipliers of order at least $N$. For independent fair bits $`B_j`$ and any nonzero multiplier $y$ at one of these primes put

~~~math
          s_N(y)=\frac1N\mathsf H\left(\sum_{j=0}^{N-1}B_j y^j\right),
                \qquad u_N=\min_{p,x}s_N(x).
~~~

Entropy is in nats. The minimum only uses the eligible multipliers. Call each input attaining it a minimizer.

Assume uniform exponential growth of the ordinary binary subset sums fails. We work at **every length** $2^k\le N\lt2^{k+1}$ outside the exceptional dyadic indices of [the exact Hasse comparison (17)–(20)](a-common-divisor-at-nearly-the-full-joint-depth.md#exact-hasse-readings-for-entropy-minimizers). These exceptional indices have finite sum of reciprocals. In the following conclusions all errors tend to zero uniformly over these lengths and every minimizer. Put

~~~math
       u=u_N,\qquad
       T=\left\lfloor(1-u^{1/4})\frac{\ln2}{u}\right\rfloor,\qquad
       M=\left\lfloor\frac{u^{-4/3}}{\ln(1/u)}\right\rfloor.
~~~

Here $u\to0$. At every minimizer $(p,x)$ the powers $x^t$ for $1\le t\le T$ still have order at least $N$. There is an absolute constant $C$ such that, uniformly for $`0<\delta<1`$,

~~~math
    \boxed{\begin{aligned}
      \#\{1\le t\le T:s_N(x^t)\le\delta\}
                        &\le C \delta T,
      \\ \#\{1\le t\le T:s_N(x^t)\le\delta\, t u\}
                        &\le c(\delta)\,\delta T .
    \end{aligned}}                                                     \tag{1}
~~~

Here $c(\delta)\to0$ as $\delta\downarrow0$. The first count has a [more precise asymptotic](#the-number-of-slow-powers-at-moving-thresholds) when $\delta\to0$ and $\delta/u\to\infty$. In particular for any fixed $`\epsilon>0`$ all but $\epsilon T$ of the powers give at least $`\exp(c_\epsilon N)`$ distinct sums, for some $`c_\epsilon>0`$. The word length, prime and original minimizer are unchanged. We also get the absolute bound

~~~math
    \boxed{\displaystyle
       \frac1T\sum_{t=1}^T s_N(x^t)\ \ge
                     \ \frac5{16}\,\Phi(\sqrt3/2)-o(1),\qquad
       \Phi(z)=\frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}2.}                   \tag{2}
~~~

There is a separate restriction when two minimizing multipliers $x,y$ at the same prime have a common power. For an absolute $`c>0`$ and any nonzero integers $a,b$ we have

~~~math
   \boxed{\displaystyle
       x^a=y^b,\qquad \max(|a|,|b|)\le c M\ln N/u
          \quad\Longrightarrow\quad
                 \max(|a|,|b|)\le\gcd(a,b)^2 .}                      \tag{3}
~~~

For example no proper positive power of $x$ through this longer range can itself be a minimizer. The estimate concerns all exponents, including those with many different prime factors.

## What minimality says about the algebraic unit

By the exact comparison, $u$ is also the least entropy per site for binary words of length $N$ evaluated at nontorsion algebraic units. Fix a minimizing unit $\alpha$ with a reduction to $x$. Write $P$ for its minimal polynomial, $d$ for its degree and $H$ for its log Mahler measure. The [degree estimate (20)](a-common-divisor-at-nearly-the-full-joint-depth.md#which-indices-can-fail-the-comparison) gives

~~~math
       d M\ln N\ll N,\qquad d\ln N/N=O(u^{4/3}\ln(1/u))=o(u).
                                                                         \tag{4}
~~~

Also

~~~math
              (1-o(1))u\le H\le u(1+C e^{-c/u}).                      \tag{5}
~~~

Indeed $H\ll u$ by the entropy and measure comparison used in that proof. The [weighted atom bound (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) on the full word gives the upper bound in (5). For the other side, **every** nontorsion unit of degree at most $d$ has log measure at least $u-d\ln(1+2N)/N$. At such a unit of log measure $H'$ the binary log support is at most $NH'+d\ln(1+2N)$. In fact distinct readings differ by a nonzero algebraic integer, so in some embedding the distance is at least one. Pack balls of radius $1/2$ in the maximum embedding norm, using that the sums at each root $z$ have modulus at most $`N\max(1,|z|)^N`$ and counting complex coordinates twice. This proves the assertion by minimality.

The polynomial $P$ cannot have the form $R(X^a)$ with $`a>1`$. Indeed $\alpha^a$ would have minimal polynomial $R$ and the first $a$ powers of $\alpha$ would be independent over $\mathbb Q(\alpha^a)$. Thus splitting the $N$ positions modulo $a$ gives a sum of entropies at $\alpha^a$ at the shorter lengths. This sum strictly exceeds the entropy for length $N$ at $\alpha^a$. The increments at that unit are nonincreasing, as they are the information on a first bit after adding increasing independent noise. Equality would require all increments through width $N$ to equal the first, $\ln2$, inconsistent with $u\to0$. This is the [strict substitution argument](a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#a-degree-bound-throughout-a-long-wait).

## A cyclic group and the orders of the conjugate ratios

We prove a bound for **all** the degree losses at once. Put

~~~math
         L=\mathbb Q(\alpha),\qquad
         e_t=[L:\mathbb Q(\alpha^t)]\qquad(t\ge1).
~~~

There is a positive integer $e$ and, for every $b\mid e$, a positive integer $`w_b`$ such that

~~~math
   \boxed{\displaystyle
        e_t\mid e,\qquad b\mid e_t\ \Longleftrightarrow
                  \ w_b\mid t,\qquad b\mid w_b,\qquad w_b\ge b^2 .}       \tag{6}
~~~

For an odd prime $q\mid e$ one has $`w_q\ge q(2q+1)`$. In particular $`e_t\mid t`$ and $`e_t\le\sqrt t`$. The simultaneous choice of one $`w_b`$ for each $b$ is important in counting exceptions. We extend the [argument for selected composite powers](../2026-12-22/the-last-whole-block-after-taking-powers-of-a-minimizer.md#which-powers-can-identify-two-roots).

Let $l$ be the least common multiple of the orders of all root-of-unity quotients of conjugates of $\alpha$, including one. Set $K=\mathbb Q(\alpha^l)$ and $e=[L:K]$. For any $t$, an embedding fixing $\alpha^t$ takes $\alpha$ to a torsion multiple, so fixes $\alpha^l$. Therefore $K\subseteq\mathbb Q(\alpha^t)$.

Let $\mu(L)$ be the finite cyclic group of roots of unity in $L$. The extension $L/K$ is abelian. To see this put $E=K(\mu(L))$ and $f=[L:E]$. The norm of $\alpha$ to $E$ divided by $\alpha^f$ is a root of unity in $L$, hence belongs to $E$. Thus $\alpha^f\in E$. The degree of $\alpha^f$ would then be at most $d/f$. Substitution of $X^f$ in its minimal polynomial gives a multiple of $P$ of degree at most $d$, so $f=1$ by the substitution exclusion. This proves the assertion because adjoining roots of unity gives an abelian extension.

Write $`G=\mathop{\mathrm{Gal}}(L/K)`$. The least positive $j$ such that $\alpha^j$ is in $K$ up to a root of unity in $L$ equals $e$. Indeed the norm gives one such exponent $e$, so the least divides it. An exponent $j$ gives a nontorsion unit in $K$ of log measure at most $(j/e)H$. This follows by summing the positive logarithms of its moduli over the embeddings of $K$, each of which has $e$ extensions to $L$. A proper divisor gives at most $H/2$, excluded by (4)–(5). The same argument applies to **any** subgroup $G'\subseteq G$ and its fixed field, with $`|G'|`$ replacing $e$.

Fix for the moment any such subgroup $G'$ of size $b$. Put $`\xi_g=g(\alpha)/\alpha`$ for $g\in G'$ and let $w$ be the order of the group generated by these roots of unity. Thus $w$ is the least exponent taking $\alpha$ into the fixed field, so $b\mid w$. We prove three facts about its action.

1. The action of $G'$ on the roots of unity of order dividing $w$ is faithful. If its kernel contained a nonidentity element, it would contain an element $g$ of prime order $q$. Then $`g^i(\alpha)=\xi_g^i\alpha`$ for all $i$, with $`\xi_g`$ of order $q$ since $\alpha$ generates $L$. Thus $[L:\mathbb Q(\alpha^q)]=q$, a forbidden substitution.

2. For $g\in G'$ write $`a_g`$ for its action exponent on $\mu(L)$. Then $`a_g\equiv1\bmod b`$. Indeed commutation gives $`\xi_h^{a_g-1}=\xi_g^{a_h-1}`$ for all $h\in G'$. Thus $`\alpha^{a_g-1}/\xi_g`$ is fixed by $G'$. The least exponent modulo torsion just proved divides $`a_g-1`$.

3. For each prime power $q^s$ exactly dividing $b$, except possibly $q^s=2$, the exact power of $q$ dividing $w$ is also $q^s$. In fact $g^b=1$ gives

~~~math
                 \xi_g^{1+a_g+\cdots+a_g^{b-1}}=1 .
~~~

The exponent in this display has $q$-adic valuation $s$. Choose positive representatives $`a_g`$. For an odd prime $q$ the sum of $q$ powers starting at one of any integer $a\equiv1\bmod q$ is congruent to $q$ modulo $q^2$ by binomial expansion. For $q=2$ with $s\ge2$ the same conclusion uses $a\equiv1\bmod4$. Split off $s$ such geometric sums successively. The remaining sum of length $b/q^s$ is nonzero modulo $q$. Thus the $q$-part of every $`\xi_g`$ has order at most $q^s$, and $b\mid w$ gives equality for the generated group.

Apply these facts first to $G$ itself. For each such $q^s$ the $q$-parts of $`\xi_g`$ give a homomorphism onto the cyclic group of order $q^s$, since the action there is trivial by facts 2 and 3. Thus the Sylow subgroup of order $q^s$ is cyclic. This conclusion is automatic for order two. The group $G$ is abelian with cyclic Sylow subgroups, hence cyclic.

For each $b\mid e$ take its unique subgroup of order $b$ and put $`w_b=w`$ as above. This subgroup fixes $\alpha^t$ exactly when $`w_b\mid t`$. By cyclicity that is equivalent to $`b\mid e_t`$. To bound $`w_b`$, let $w'$ be its largest divisor coprime to $b$. The action on all other prime parts is trivial by facts 2 and 3, with a possible exception when $2$ exactly divides $b$ and $`4\mid w_b`$. Without that exception faithfulness gives $b\le\varphi(w')\le w'$ and hence $`w_b\ge b^2`$. In the exceptional case the action on the two-part has order at most two, since the automorphism group of a cyclic group of order a power of two has order a power of two. Thus $b\le2\varphi(w')\le2w'$ and $`w_b\ge 2b w'\ge b^2`$. For odd prime $b=q$, we have $q\mid\varphi(w')$ so some prime dividing $w'$ is one modulo $q$ and hence at least $2q+1$. This proves all assertions in (6).

## Counting the powers and their entropies

For $Y\ge1$, (6) gives

~~~math
      \#\{t\le T:e_t\ge Y\}
                \le\sum_{b\mid e,\,b\ge Y}\lfloor T/w_b\rfloor
                \ll T/Y .                                             \tag{7}
~~~

Here and below $t$ is positive. In any interval of $m$ consecutive integers in $[1,T]$, the number with $`e_t>1`$ is at most

~~~math
         m\left(\frac14+
           \sum_{q\ge3,\ q\ {\rm prime}}\frac1{q(2q+1)}\right)
                            +O(\sqrt T)\le\frac38m+O(\sqrt T).
                                                                         \tag{8}
~~~

Indeed count multiples of $`w_q`$ for primes $q\mid e$ with $q\le\sqrt T$. For the last inequality bound the sum by $`\frac12\sum_{i\ge1}(2i+1)^{-2}\le\frac18\sum_{i\ge1}1/(i(i+1))`$. On the full interval $[1,T]$ the error term can be dropped by using integer parts.

For each $t$ write $`P_t`$ for the minimal polynomial of $\alpha^t$. Its degree is $`d/e_t`$ and its log measure is

~~~math
                             H_t=tH/e_t .
~~~

For $1\le t\le T$, (4)–(5) give $`d\ln N+NtH<\ln p`$ for large $N$. Thus every difference of binary words at $x^t$ lifts to an equality at $\alpha^t$ if it vanishes modulo $p$. Otherwise the nonzero integral norm at $\alpha^t$ would have modulus at most $`N^{d/e_t}\exp(NH_t)<p`$ while divisible by $p$. The same estimate on powers minus one gives the asserted order. Consequently the entropy at $x^t$ equals the entropy of the algebraic reading.

We use the following bound at every such power,

~~~math
   \boxed{\displaystyle
       \frac{\Phi(\sqrt3/2)}{\ln2}\,H_t
          \le \Phi(\sqrt{1-e^{-2H_t}})\le s_N(x^t)
          \le H_t+\frac{d\ln(1+2N)}{N e_t}.}                           \tag{9}
~~~

The upper bound follows from embedding packing. For the lower bound use the [linear prediction argument](the-rank-and-the-common-factor-from-one-entropy-increment.md#what-a-second-factor-at-the-same-residue-must-cost) at the first bit. For clarity, any real polynomial multiple $V$ of $`P_t`$ has coefficient norm at least $`|V(0)|e^{H_t}`$ by Jensen and Parseval and the unit constant term. Thus the squared projection of the first coordinate vector onto the orthogonal complement of the fitting multiples of $`P_t`$ is at least $`1-e^{-2H_t}`$. For independent centered signs in place of the bits this squared projection equals the second moment of the least-squares linear predictor of the first sign from the remainder. The conditional mean given the reading has at least this second moment. The mutual information of the sign with the reading is the expectation of $\Phi$ at that conditional mean. Since $`\Phi(z)=\sum_{j\ge1}z^{2j}/(2j(2j-1))`$, Jensen gives the middle lower bound for the information, hence for entropy per site by decreasing increments. Finally $\Phi(z)/(-\frac12\ln(1-z^2))$ decreases on $(0,1)$, since the ratios of the corresponding power series coefficients are $1/(2j-1)$, decreasing in $j$. This follows also by cross multiplication at two arguments and pairing opposite indices. Use $`H_t\le\ln2`$ to obtain the first inequality.

Now $`s_N(x^t)\gg t/(e_t T)`$ by (5) and (9). On $[T/2,T]$ this and (7) already give an upper bound $O(\delta T)$ for the first count restricted to that interval. On the full interval remove all $t$ with $`e_t>1/\delta`$ at a cost $O(\delta T)$. For $`e_t=b\le1/\delta`$ a slow power must be a multiple of $`w_b`$ of size at most $C\delta bT$, giving at most $C\delta T/b$ choices. Summing gives a preliminary bound $O(\delta\ln(2/\delta) T)$ for the first count. We remove the logarithm below. To prove (2) sum (8) over all terminal intervals in $[1,T]$ to get

~~~math
                \sum_{t\le T,\,e_t=1} t\ge (5/16-o(1))T^2 .
~~~

Using (9) and $TH\to\ln2$ proves (2).

## Common powers at the same prime

Suppose $x,y$ are minimizers at the same prime, with minimizing lifts $\alpha,\beta$. The bounds (4)–(5) hold for both. If $x^a=y^b$, take positive exponents by replacing lifts and inputs by inverses when necessary. The operation reverses the word up to multiplication by a unit and preserves minimality. The minimal polynomials of $\alpha^a$ and $\beta^b$ have a common root modulo $p$. If distinct, their nonzero resultant would be divisible by $p$. But its log absolute value is bounded by

~~~math
        (d_1+d_2)\left(\tfrac12\ln(d_1+d_2)+aH_\alpha+bH_\beta\right)
                   \le o(N)+O(cN)<\ln p ,
~~~

where $`d_1,d_2`$ are the degrees of the two original lifts. This follows from Hadamard on the Vandermonde rows for both lists of powered conjugates and the two nonzero integral discriminants, as in the [uniqueness argument](a-common-divisor-at-nearly-the-full-joint-depth.md#which-indices-can-fail-the-comparison). We used (4) and the size restriction of (3), choosing the absolute $c$ small. Thus after conjugating one lift we have $\alpha^a=\beta^b=\lambda$.

Put $K'=\mathbb Q(\lambda)$, $`e_a=[\mathbb Q(\alpha):K']`$, $`e'_b=[\mathbb Q(\beta):K']`$ and $`A=a/e_a`$, $`B=b/e'_b`$, both integers by (6). Let $h=\gcd(A,B)$. Write $`\rho_\alpha,\rho_\beta`$ for the respective norms of the two units to $K'$. At each embedding of $K'$ their log moduli are respectively $1/A,1/B$ times the log modulus of $\lambda$. Take integers $u',v'$ satisfying $u' B+v' A=h$. Then $`\rho_\alpha^{u'}\rho_\beta^{v'}`$ is a nontorsion unit of degree at most $`\min(d_1,d_2)`$ and log measure at most

~~~math
         \frac{h}{AB}\ln M(\lambda)
                =\frac hB H_\alpha=\frac hA H_\beta .
~~~

By the degree and measure comparison after (5), neither fraction can be at most $1/2$. Hence $A=B$. This common integer divides both $a,b$ and is at least $\max(\sqrt a,\sqrt b)$ by (6), proving (3).

## The cost of large degree losses

The point of the next argument is the uniform summability

~~~math
             \boxed{\displaystyle
          \sum_{b\mid e}\frac b{w_b}\ll1,\qquad
          \sup\sum_{b\mid e,\,b>Y}\frac b{w_b}\longrightarrow0
                         \quad(Y\to\infty).}                          \tag{10}
~~~

The supremum is over all the cyclic groups with the properties proved above. The separate inequalities $`w_b\ge b^2`$ would only give harmonic weights.

Consider the action of $G$ on the group of order $`w_e`$. For each prime power $q^s$ exactly dividing $e$, other than $q^s=2$, its cyclic Sylow subgroup must act faithfully on at least one prime part $r^v$ of $`w_e`$ with $r$ coprime to $e$. Indeed the combined action is faithful, and the kernels on a cyclic group of prime power order are nested. The action on the prime parts dividing $e$ is trivial by facts 2 and 3 above, apart from a possible two-part with action of order two when $2$ exactly divides $e$. That exception cannot detect any odd-order subgroup.

Choose one such prime $r$ for each $q^s$. Group powers assigned the same prime $`r_i`$ into their product $`m_i`$. The $`m_i>1`$ are pairwise coprime, and

~~~math
       m_i\mid r_i-1,\qquad
       \gcd(b,m_i)>1\quad\Longrightarrow\quad r_i\mid w_b
                   \qquad(b\mid e).
~~~

Indeed $q^s$ divides $`\varphi(r_i^v)`$ and $`q\ne r_i`$, giving the first assertion. For the second, if $`q\mid\gcd(b,m_i)`$ the order-$`q`$ subgroup acts nontrivially on the $`r_i`$-part. An element $h$ of order $q$ acts nontrivially even modulo $`r_i`$, since the kernel of reduction on automorphisms has order a power of $`r_i`$. Some $`\xi_g`$ has nontrivial $`r_i`$-part by the definition of $`w_e`$. Thus $`\xi_g^{a_h-1}=\xi_h^{a_g-1}`$ has nontrivial $`r_i`$-part, proving $`r_i\mid w_b`$.

Write $\tau(m)$ here for the number of positive divisors. The separate primes $`r_i`$ are coprime to $b$, and $`b\mid w_b`$. Summing according to the nontrivial components of $b$ in the pairwise coprime $`m_i`$ gives

~~~math
        \sum_{b\mid e}\frac b{w_b}
                 \le 2\prod_i(1+A_i),\qquad A_i=\frac{\tau(m_i)-1}{r_i}.
                                                                         \tag{11}
~~~

The factor two allows the unassigned power $2$ when it occurs. We show $`\sum_i A_i`$ bounded with a uniformly vanishing tail over $`m_i>B`$. This proves both claims in (10), since $`b>2 B!`$ requires a nontrivial component at some $`m_i>B`$. The contribution of such terms to (11) is at most $`2\prod_i(1+A_i)\sum_{m_i>B} A_i`$.

For composite $`m_i`$ let $`p_i`$ be its least prime factor. These primes are all distinct. The elementary bound $\tau(m)\ll m^{1/4}$ follows by bounding each prime-power factor $a+1$ by $p^{a/4}$ for $p\ge16$, absorbing the bounded ratios at smaller primes. Thus $`A_i\ll m_i^{-3/4}\le p_i^{-3/2}`$. For the tail use $`m_i^{-3/4}\le B^{-1/8}p_i^{-5/4}`$ when $`m_i>B`$. For prime $`m_i`$ the following sieve estimate gives the required assertion.

### Prime pairs with one prime dividing the other minus one

For distinct primes $q$ with one prime $r(q)\equiv1\bmod q$ chosen for each, the sum of $1/r(q)$ is bounded absolutely with uniformly vanishing tails. Indeed take $X=2^j$ and $`X\le q<2X`$. Write $r(q)=kq+1$. The part with $`k>j^2`$ contributes at most $1/j^2$. For each $k\le j^2$ we claim

~~~math
       \#\{X\le n<2X:n,\ kn+1\text{ both prime}\}
            \ll X(1+\ln k)^2/(\ln X)^2.                               \tag{12}
~~~

After weighting by $1/(kX)$ and summing over these $k$, this gives $O((1+\ln j)^3/j^2)$, summable over $j$.

Here are details of a square-weight sieve for (12). Put $z=X^{1/10}$ and let $\mathcal D$ be the squarefree integers at most $z$ coprime to $2k$. On squarefree integers coprime to $2k$ put

~~~math
             g(d)=\prod_{p\mid d}\frac2p,\qquad
             h(d)=\prod_{p\mid d}\frac2{p-2},\qquad
             G_0=\sum_{d\in\mathcal D}h(d).
~~~

Choose real weights $`\lambda_d`$ on $\mathcal D$ by

~~~math
      y_a=\sum_{a\mid d,\,d\in\mathcal D}\lambda_d g(d)
                   =\mu(a)h(a)/G_0\qquad(a\in\mathcal D),
~~~

where $\mu$ is the Möbius function. By inversion $`\lambda_1=1`$ and $`|\lambda_d|g(d)\le\sum_a |y_a|=1`$, so $`|\lambda_d|\le d`$. The square of $`\sum_{d\mid n(kn+1),\,d\in\mathcal D}\lambda_d`$ is one on the counted pairs for large $X$. In the expanded sum, a least common multiple $l=[d,e']$ contributes $Xg(l)+O(l)$ integers before weighting since there are two forbidden residues per prime. The total error is $O(z^6)$. The coefficient of $X$ is

~~~math
       \sum_{d,e'\in\mathcal D}\lambda_d\lambda_{e'}g([d,e'])
                 =\sum_{a\in\mathcal D} y_a^2/h(a)=1/G_0 ,
~~~

using $`1/g(\gcd(d,e'))=\sum_{a\mid d,\,a\mid e'}1/h(a)`$.

Finally $`\sum_{n\le z}\tau(n)/n\gg\ln^2 z`$ by summing products of two integers at most $\sqrt z$. Factor each $n$ as $da$ with $d$ the product of the primes outside $2k$ occurring exactly once. The two factors are coprime, $d\in\mathcal D$, and $\tau(d)/d\le h(d)$. The allowed $a$ contribute a total weight at most

~~~math
  \prod_{p\mid 2k}(1-1/p)^{-2}
    \prod_{p\nmid 2k}\left(1+\sum_{v\ge2}(v+1)p^{-v}\right)
         \ll(1+\ln k)^2 .
~~~

The second product converges. For the first, the square root is bounded by an absolute constant times $`\prod_{p\mid 2k}(1+1/p)\le\sum_{j\le 2k}1/j`$. This proves $`G_0\gg\ln^2 z/(1+\ln k)^2`$ and hence (12).

## The number of slow powers at moving thresholds

If $`s_N(x^t)\le\delta`$ for $t\le T$, then $`t\le C\delta e_t T`$ by (9). For $`e_t=b`$ this leaves at most $`C\delta bT/w_b`$ choices. Summing and using (10) gives the first bound in (1). For the second, $`s_N(x^t)\le\delta t u`$ requires $`e_t\ge c/\delta`$ by (9). Its count is at most

~~~math
                 T\sum_{b\mid e,\, b\ge c/\delta}\frac1{w_b}
                                  =o_{\delta\downarrow0}(\delta T)
~~~

by the uniform tail in (10).

More precisely, for any $\delta\to0$ with $\delta/u\to\infty$,

~~~math
   \boxed{\displaystyle
        \#\{1\le t\le T:s_N(x^t)\le\delta\}
              =\frac\delta u\big(C_\alpha+o(1)\big),\qquad
        C_\alpha=\sum_{b\mid e}\frac{\varphi(b)}{w_b},\quad
                         1\le C_\alpha\ll1.}                          \tag{13}
~~~

For each divisor $b$ of $e$ write $`\pi_b`$ for the natural density of the integers with $`e_t=b`$. The sequence is periodic by (6). Möbius inversion gives, for real $X\ge1$,

~~~math
 \begin{aligned}
      \pi_b&=\sum_{b\mid j,\,j\mid e}\frac{\mu(j/b)}{w_j},
      \\ \#\{1\le t\le X:e_t=b\}&=X\pi_b+O(\sqrt X/b).
 \end{aligned}                                                        \tag{14}
~~~

Indeed the count uses $`\lfloor X/w_j\rfloor`$ in place of $`1/w_j`$. There are at most $\sqrt X/b$ multiples $j$ of $b$ below $\sqrt X$. The remaining floor errors total at most $`\sum_{j\ge\sqrt X,\,b\mid j}X/j^2\ll\sqrt X/b`$. Also $`\sum b\pi_b=C_\alpha`$ by averaging $`e_t=\sum_{j\mid e_t}\varphi(j)`$, and $`b\pi_b\le b/w_b`$.

Let $D=\delta/u$. Uniformly for $1\le t\le T$ with $`t/e_t=O(D)`$, (9) gives $`s_N(x^t)=(1+o(1))u t/e_t`$, since $\Phi(\sqrt{1-e^{-2y}})\sim y$ at zero and the upper error in (9) is $o(u)$. Every power counted in (13) belongs to this range. For any fixed $B$, sum (14) for $b\le B$ with $X=(1\pm o(1))Db$, using upper and lower bounds on the cutoff. These widths are below $T$ eventually, and the error is $`O_B(\sqrt D)=o(D)`$. This gives $`D\sum_{b\le B} b\pi_b+o_B(D)`$ such powers. For $`b>B`$ both the remaining count and remaining main term are at most an absolute constant times $`D\sum_{b>B,\,b\mid e}b/w_b`$. Let $B$ increase using (10) to obtain (13).

The estimates give a uniform lower bound on average along these powers. They leave open a uniform positive lower bound at the original minimizing input, where $t=1$.
