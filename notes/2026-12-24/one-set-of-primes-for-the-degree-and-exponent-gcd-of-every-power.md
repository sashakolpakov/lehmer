# One set of primes for the degree and exponent gcd of every power

## Simultaneous control on a multiplicatively closed set

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Assume its minimal polynomial has exponent gcd one, and that no nontorsion unit of degree at most $d$ has log measure at most $H/2$. These are the [conditions on the fitted unit at retained widths](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs). Put

~~~math
    e_m=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)],\qquad
    a_m=\gcd\{j>0:[T^j]P_m\ne0\},
~~~

where $`P_m`$ is the minimal polynomial of $\alpha^m$. The degree loss and exponent gcd have a common description.

**Theorem.** There is a finite set $\mathcal P$ of primes including $2$ with the following bounds, uniform in the unit. Define $`U(m)=\prod_{P\in\mathcal P,\ P\mid m}P`$. Then

~~~math
   \boxed{\displaystyle
      \max_{j\ge1} e_{m^j} a_{m^j}\le U(m),\qquad
      \frac{\#\{m\le X:U(m)\ge T\}}{X}
          \ll \frac{1+\ln\ln T}{\ln T}\quad (T\ge3,\ X\ge1).}           \tag{1}
~~~

For $X\ge3$,

~~~math
 \boxed{\displaystyle
    \frac{\#\{m\le X:U(m)=1\}}{X}
          =\prod_{P\in\mathcal P}(1-1/P)
                +O\left(\frac{1+\ln\ln X}{\ln X}\right),
        \qquad \prod_{P\in\mathcal P}(1-1/P)\gg1 .}                   \tag{2}
~~~

In particular, in every sufficiently large dyadic interval a positive fraction of **all integers** belong to a common multiplicatively closed set of odd strides on which both invariants are one. This extends the [degree loss estimates](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md) to include the extra splitting in the [independent row tests](independent-tests-on-the-rows-of-an-odd-stride.md#independent-tests-on-the-rows). On this set the powered unit has log measure $mH$, no splitting is needed, and arbitrary products of these strides retain those two properties. The analytic size restrictions for the row tests still apply.

## An exact formula for the two obstructions together

Let $N$ be the lcm of the orders of all torsion ratios $\alpha'/\alpha$ with $\alpha'$ a conjugate, including the identity. Let $K=\mathbb Q(\alpha)$, $E=\mathbb Q(\alpha^N)$ and $`G=\mathop{\mathrm{Gal}}(K/E)`$. Write $`e=|G|`$. By the [tiling argument](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate), the extension is abelian Galois. Its ratios $`\xi_\sigma=\sigma(\alpha)/\alpha`$ generate $`\mu_N`$ and belong to $K$. Moreover $e\mid N$, the action of $G$ on $`\mu_e`$ is trivial, and the map $`\sigma\mapsto[\xi_\sigma]`$ identifies $G$ with the cyclic quotient $`\mu_N/\mu_{N/e}`$. Indeed the kernel is trivial since the homomorphism onto this quotient has source and target of equal size.

Write $`N_m=N/\gcd(N,m)`$ and let $`D_m`$ be the kernel of the action of $G$ on $`\mu_{N_m}`$. Then

~~~math
                      \boxed{ e_m a_m=|D_m|.}                       \tag{3}
~~~

To see this put $y=\alpha^m$. The subgroup fixing $y$ has order $`e_m`$, since every embedding fixing $y$ takes $\alpha$ to a conjugate with torsion ratio and hence fixes $E$. The set of ratios

~~~math
                       F_m=\{\sigma(y)/y:\sigma\in G\}
~~~

has size $`e/e_m`$ and generates $`\mu_{N_m}`$. It consists of all torsion ratios with denominator $y$ among the conjugates of $y$. Indeed a ratio whose $m$-th power is torsion is itself torsion.

The translation stabilizer of $`F_m`$ under multiplication is exactly $`\mu_{a_m}`$. For one inclusion, the minimal polynomial of $y$ is a polynomial in $`T^{a_m}`$, so rotation by these roots of unity preserves the set. Conversely, if multiplication by a root of order $l$ preserves $`F_m`$, then $`y\mu_l`$ consists of conjugates. Applying all embeddings shows the same for every conjugate of $y$, as the subgroup $`\mu_l`$ is invariant. The polynomial, having nonzero constant coefficient, then has all exponents divisible by $l$. In particular $`a_m\mid e/e_m`$ by the free action on $`F_m`$.

For $\sigma\in G$ and $\lambda=\sigma(y)/y$, commutativity gives

~~~math
                \frac{\sigma(\tau(y)/y)}{\tau(y)/y}
                               =\frac{\tau(\lambda)}{\lambda}
                                         \quad(\tau\in G).
~~~

If $`\sigma\in D_m`$ the left side is one, so the cocycle formula gives $`\lambda F_m=F_m`$. If $`\lambda F_m=F_m`$, then $`\lambda\in\mu_{a_m}\subseteq\mu_e`$, so the right side is one. This forces $`\sigma\in D_m`$ since the ratios generate $`\mu_{N_m}`$. Counting the $`e_m`$ preimages of each of the $`a_m`$ stabilizing ratios proves (3). In particular the action on $`\mu_N`$ is faithful by the original exponent gcd assumption.

For a generator of $G$ acting by exponent $t$ on $`\mu_N`$, (3) gives the explicit divisor test

~~~math
           u\mid e_m a_m\quad\Longleftrightarrow\quad
           \frac{N}{\gcd(N,t^{e/u}-1)}\mid m
                                \qquad (u\mid e).                    \tag{4}
~~~

Indeed $G$ has a unique subgroup of order $u$. It acts trivially on $`\mu_{N_m}`$ exactly when $`N_m\mid t^{e/u}-1`$. The formula includes $N=1$ by taking $t=1$.

## Choosing one prime for each primary subgroup

Start $\mathcal P$ with $2$. For every odd prime $r\mid e$ select an odd prime $`P_r`$ on whose roots of prime order the subgroup of order $r$ acts nontrivially. Make the same selection for $r=2$ if $4\mid e$. We justify the choices.

The ratio of a generator of $G$ generates $`\mu_N`$, since all other ratios are products of its powers. In particular $N\mid1+t+\cdots+t^{e-1}$, with $t\equiv1\bmod e$. For odd $r\mid e$ or $r=2$ with $4\mid e$, the $r$-valuation of this sum is $`v_r(e)`$. This follows by factoring into prime steps. At a step of length prime to $r$ the corresponding geometric sum is a unit modulo $r$. At a step of length $r$ its value is $r\bmod r^2$ by expansion about one, using $t\equiv1\bmod4$ for $r=2$. Thus $`v_r(N)=v_r(e)`$ in these cases, and $G$ acts trivially on the $r$-part.

Faithfulness forces the subgroup of order $r$ to act nontrivially on some other primary part. Its action remains nontrivial on roots of the underlying prime order $`P_r`$, since the kernel of reduction on the automorphisms of that primary part is a $`P_r`$-group. In particular $`P_r`$ is odd. The whole $r$-Sylow subgroup acts faithfully there, since every nontrivial subgroup would contain the subgroup of order $r$. Consequently

~~~math
             P_r\nmid e,\qquad r^{v_r(e)}\mid P_r-1 .
~~~

If $`r\mid |D_{m^j}|`$ for any $j\ge1$, necessarily $`P_r\mid m`$, since otherwise $`\mu_{P_r}\subseteq\mu_{N_{m^j}}`$. For the omitted case $`v_2(e)=1`$, either the involution acts nontrivially on some odd primary part, in which case add the corresponding $`P_2`$ as above, or its nontrivial action is on the two-part and $`2\mid |D_{m^j}|`$ requires $2\mid m$. Group all selected $r$ with the same $`P_r=P`$. The product of their full prime powers divides $P-1$. Thus $`|D_{m^j}|`$ divides the lcm of the $P-1$ for odd $P\in\mathcal P$ dividing $m$, including $2$ in the lcm when $m$ is even and taking the empty lcm as one. Bounding each group separately and adding the possibly unassigned factor two gives $`|D_{m^j}|\le U(m)`$, proving the deterministic part of (1).

## The uniform sieve estimate

We claim that for $Y\ge3$,

~~~math
       \#(\mathcal P\cap[Y,2Y))
                      \ll \frac{Y(1+\ln\ln Y)}{(\ln Y)^2}.           \tag{5}
~~~

Choose one witness $r$ for each such $P$, so $P=kr+1$ and the $r$ are all distinct. For $k>\ln Y$, all the witnesses are primes at most $2Y/\ln Y$, giving $O(Y/(\ln Y)^2)$ possibilities by the elementary prime upper bound. For $k\le\ln Y$ use the [pair estimate (8) and mean value (9)](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md#an-elementary-estimate-for-pairs-of-primes) on the bounded number of dyadic ranges $r\asymp Y/k$. Their sum is

~~~math
        \ll\frac{Y}{(\ln Y)^2}
             \sum_{k\le\ln Y}\frac1k\left(\frac{k}{\varphi(k)}\right)^2
                \ll \frac{Y(1+\ln\ln Y)}{(\ln Y)^2}.
~~~

Thus $`\sum_{P\in\mathcal P}1/P\ll1`$, proving the product lower bound. We give the uniform errors because the period can be much larger than $X$.

For any experiment choosing a subset of $\mathcal P$ with inclusion probabilities at most $1/P$ and joint inclusion probabilities at most $1/(P P')$ for distinct primes, let $V$ be the product chosen. By dyadic summation in (5), the probability of choosing any prime above $T\ge3$ is $\ll (1+\ln\ln T)/\ln T$. For the smaller primes the second moment of the sum of the chosen logarithms is at most

~~~math
  \sum_{\substack{P\in\mathcal P\\P\le T}}\frac{(\ln P)^2}{P}
       +\left(\sum_{\substack{P\in\mathcal P\\P\le T}}
                            \frac{\ln P}{P}\right)^2
    \ll \ln T(1+\ln\ln T)+(1+\ln\ln T)^4 .
~~~

Indeed the bin $[2^i,2^{i+1})$ contributes $O(1+\ln(1+i))$ in the first sum and $O((1+\ln(1+i))/i)$ inside the square. Markov's inequality proves the claimed tail for $V$. Apply this first to the primes dividing a uniform integer through $\lfloor X\rfloor$, using the floor counts for joint divisibility, to prove (1).

For (2), expand by inclusion and exclusion over the squarefree products $D$ of primes in $\mathcal P$, including $D=1$. Replacing $\lfloor X/D\rfloor/X$ by $1/D$ costs at most

~~~math
              X^{-1/2}\sum_D1/D +\sum_{D>\sqrt X}1/D .
~~~

The first sum without its prefactor is bounded by $`\prod_{P\in\mathcal P}(1+1/P)\ll1`$. The second sum divided by this product is exactly the tail probability at $\sqrt X$ for independent choices with probabilities $1/(P+1)$. Apply the preceding estimate, absorbing bounded $X$ into the constant. This proves (2).
