# The half-width threshold for two readings of one binary word

Let $n=\lfloor\log_2 p\rfloor$, and let $S_n(x)$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$ in the prime field. Draw two independent uniform binary words and let $W$ be their difference polynomial. For a prime stride $q$ put
$$
 c_q(x)=\Pr\{W(x)=W(x^q)=0\},\qquad r=(n-2q)_+.
$$
Both readings use the same word. On one set of primes of relative natural density one, the following statements hold simultaneously for every prime $n/3\le q\le n$ and every $x$ of multiplicative order greater than $n^2$.

* If $x^q$ is a root of either $T^2-T-1$ or $T^2+T-1$ modulo $p$, then $c_q(x)=2^{-n}Z_r+O(n^8/p)$.
* At every other $x$, one has $c_q(x)=2^{-n}+O(n^8/p)$.

The sequence $Z_r$ has $Z_0=Z_1=Z_2=1$, $Z_3=1+1/256$, and $Z_r\asymp\rho^r$, where $\rho=1.0044195416\ldots$ is the positive root above one of
$$
                 (\rho-1)(\rho^2-1/8)=1/256.
$$
Consequently the pair of readings attains at least $p/O(n^8)$ distinct pairs of values for $q\ge (n-2)/2$. The same conclusion with a possibly larger polynomial loss holds for $q\ge n/2-O(\ln n)$. For any prescribed prime stride in the stated range with $(n-2q)/\ln n\to\infty$, at a set of primes of density $1/2$ there are high-order marks with $2^n c_q(x)=(1+o(1))Z_r$. This is a threshold for collision probability. A separate argument below also gives a loss in the **number of distinct joint values**.

There is a bound for the two original, separately counted sumsets throughout the range,
$$
                 |S_n(x)|\,|S_n(x^q)|\gg p/n^8.                      \tag{1}
$$
In particular, a powered reading with at most $p^\delta$ sums forces at least a constant times $p^{1-\delta}/n^8$ sums at the original multiplier. At an exceptional quadratic reading the original support itself has the more precise value
$$
                |S_n(x)|=(1+o(1))\,2^n(7/8)^r
                \qquad\text{if }r/\ln n\to\infty.                    \tag{2}
$$

A separate estimate below gives a sharp threshold at one third of the word length for the ordinary count at $x$ when the reading at $x^q$ has small collision entropy.

## Which characteristic-zero collisions survive both readings

Take any nonzero signed word $W$ of degree below $n$, omitting initial monomials when appropriate. Suppose a common rational irreducible factor of $W(T)$ and $W(T^q)$ has a nontorsion root $\alpha$. It is a unit. Write $\beta=\alpha^q$, $E=\mathbb Q(\beta)$ and $e=[\mathbb Q(\alpha):E]\le q$. Since the minimal polynomial of $\beta$ divides $W$, its logarithmic Mahler measure $H(\beta)$ is at most $\frac12\ln n$ by Parseval and Jensen. If $e<q$ then choose integers $u,v$ with $ue+vq=1$. The unit $\gamma=N_{\mathbb Q(\alpha)/E}(\alpha)^u\beta^v$ satisfies $\gamma^q=\beta$. Thus $\mathbb Q(\gamma)=E$ and $H(\gamma)=H(\beta)/q$. This contradicts the lower bound $H(\gamma)\gg (\ln\ln n/\ln n)^3$ for a nontorsion unit of degree at most $n$, for all sufficiently large $n$. This use of the lower bound is uniform in $W$ and $q$. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

It follows that $e=q$. If $Q$ is the minimal polynomial of $\beta$ of degree $s$, then $Q(T^q)$ is the minimal polynomial of $\alpha$, by the tower law. The two irreducibles are distinct by degree, hence $Q(T)Q(T^q)\mid W(T)$ and $s(q+1)<n$. A rational unit is torsion, so $s\ge2$. This excludes every native collision for $2q+2\ge n$. In the rest of the range $q\ge n/3$, we must have $s=2$. Each of the $q$ coefficient lists in a fixed residue class modulo $q$ gives a signed polynomial of degree at most two which vanishes at $\beta$, by division by $Q(T^q)$. A nonzero list equals $\pm Q$, and the only monic signed unit quadratics with a nontorsion root are the two in the statement. In particular
$$
        W(T)=Q(T^q)C(T),\quad \deg C<r,\quad Q(T)\mid C(T).
$$
The coefficients of $C$ are signed digits, and every such $C$ gives a simultaneous return at every $x$ with $Q(x^q)=0$. The last assertion uses $Q(T)\mid C(T)$ at the second reading. Conversely $Q(T)$ is coprime to $Q(T^q)$ since no $q$-th power of a root of $Q$ is a conjugate of that root. The absolute logarithmic heights distinguish them.

## Exceptional primes for modular collisions

Fix a binary dyad $2^n<p<2^{n+1}$. For each nonzero draw $W$, consider its at most $n$ irreducible factors $P$, normalized to be monic, and every tested prime $q$. If $P\nmid W(T^q)$, the nonzero integer resultant has logarithm of its absolute value at most
$$
             (\deg P)\ln n+q(n-1)\ln M(P)=O(n^2\ln n),
$$
where the first term bounds the coefficient length of $W$ and $M(P)\le\sqrt n$. Thus for each $W$ at most $O(n^3\ln n)$ primes on the dyad divide one of these resultants, uniformly over both the factors and the strides. At any remaining prime a simultaneous modular return has a genuine common factor vanishing at its marked input. Cyclotomic factors cannot occur at order above $n^2$ for large $n$: the order of a root from $\Phi_m$ divides $m$, and $\varphi(m)<n$ implies $m<n^2$ for large $n$ by the standard totient bound $\varphi(m)\gg m/\ln\ln(3m)$.

Average the indicator that a prime is charged by a draw. The total expected charge across the dyad is $O(n^3\ln n)$. Markov's inequality removes $o(2^n/n)$ primes so that the exceptional draw probability at each remaining prime is $O(n^8/p)$. It bounds the excess for **all** eligible marks and strides at that prime. A nonzero residue cannot be a common root of the two displayed quadratics at odd $p$. This proves the positive additive error bound once the native probability has been evaluated.

## Counting the surviving differences

The zero difference word has probability $2^{-n}$. A difference with $k$ occupied sites has probability $2^{-n}2^{-k}$. The three copies of $C$ in $Q(T^q)C$ are disjoint and have equal weight, giving
$$
           Z_r=\sum_{\deg C<r,\ C(\phi)=0} (1/8)^{|\mathrm{supp}\,C|},
           \qquad \phi=(1+\sqrt5)/2,
$$
where the sum includes the zero signed word. The substitution $T\mapsto -T$ handles the second quadratic. Read coefficients from high to low. Any prefix on a returning path has real value of magnitude strictly less than $1/(\phi-1)=\phi$, by summing the geometric tail of the remaining finite digits. From zero, the update $v\mapsto\phi v+c$ within this interval allows only $0,\ \pm1,\ \pm(\phi-1)$. Write $s=1/8$. The generating matrix on the three classes $0,\ \{\pm1\},\ \{\pm(\phi-1)\}$, with transitions weighted by $s$ for a nonzero input, is
$$
        B=\begin{pmatrix}1&2s&0\\0&0&s\\s&1&0\end{pmatrix},
        \qquad Z_r=(B^r)_{00}.
$$
It is primitive. Its characteristic polynomial gives the stated Perron root.

For a prescribed $q=q(n)$ in the stated range, the quadratics have roots at primes $p\equiv\pm1\pmod5$, apart from $p=5$. These primes have density $1/2$. The primes $p\equiv1\pmod q$ have relative proportion $O(1/q)$ on the binary dyad by Brun–Titchmarsh, so almost all remaining primes admit a $q$-th root of every residue. Roots $b$ of the quadratics have order above $n^2$ outside a density-zero set: all exceptions divide the product of the nonzero $\mathrm{Res}(Q,T^j-1)$, $1\le j\le n^2$, whose log size is $O(n^4)$. For $x^q=b$, the order of $x$ is at least the order of $b$. This gives the asserted density. [Brun–Titchmarsh inequality](https://dms.umontreal.ca/~andrew/PDF/Book.To2.5.pdf#page=45)

There is also a combinatorial bound for **distinct** joint values on these marks. The nine nonzero sites of $Q(T)Q(T^q)$ fit in an interval of length $2q+3$. Among its $r-2$ admissible translates for $r\ge3$, one can select at least $(r-2)/81$ with pairwise disjoint supports: each selection removes at most $9^2$ possible shifts. On each selected group at least two of the $2^9$ words have the same joint value. The whole joint support is at most $2^n(511/512)^{(r-2)/81}$. This rules out even $p/\mathrm{poly}(n)$ distinct joint values if $r/\ln n\to\infty$ at the stated primes.

## Returning to the original word

At a quadratic reading $b=x^q$, split the original word into its $q$ residue classes modulo $q$. In characteristic zero take its residues modulo the monic polynomial $Q(T^q)$. There are $Y=2^n(7/8)^r$ distinct residues. Each lane of length at most two is injective; each of the $r$ lanes of length three has exactly seven values. The lengths are at most three throughout the range. Reduction at $x$ maps the $Y$ classes onto the ordinary $S_n(x)$.

For completeness, $Q(T^q)$ is irreducible for either of these fixed quadratics at all sufficiently large prime $q$. Choose any $q$-th root of a root of $Q$. The same norm and Bézout argument above would otherwise give a nontorsion unit in that fixed quadratic field of measure $\exp(H(\phi)/q)$, contrary to the positive gap in bounded degree. Now choose one binary representative from each class. A difference $V$ of distinct representatives is coprime to $Q(T^q)$; its resultant has log absolute value at most $2q\ln n+n\ln M(Q)$, since $M(Q(T^q))=M(Q)$. For each $Q,q$ average the dyadic prime divisors over two independent, uniformly chosen representatives, counting unequal pairs only. Summing also over $Q,q$ still has total expected charge $O(n\ln n)$. After removing a density-zero set of primes, every one of these modular collision probabilities for distinct representatives is $O(n^8/p)$. Cauchy–Schwarz yields
$$
              \frac{Y}{1+O(n^8Y/p)}\le |S_n(x)|\le Y.
$$
This proves (2), and always gives $|S_n(x)|\gg Y/n^8$. At $b$ the native binary sums have exactly their modular partition for large $p$, since every nonzero norm of a difference is at most $n^2\phi^n<p$. The even sites give at least $2^{\lceil n/2\rceil}$ sums because $\phi^2>2$; signs and the choice of conjugate preserve that count. Since $r\le n/3$, these bounds imply (1) at the quadratic readings. At all other marks the joint support is at least $1/c_q(x)\gg p/n^8$ and is contained in $S_n(x)\times S_n(x^q)$, proving (1) there as well.

## A sharp one-third threshold for the original multiplier

Put $D(p)=\sqrt p/(\sqrt{\ln p}\,\ln\ln p)$ and let $K_2(b)$ denote the reciprocal of the fair collision probability at $b$. There is an absolute constant $A$ such that on a density-one set of primes, for every $x$ of order greater than $n^2$ and every prime $n/4\le q\le n$ with $K_2(x^q)\le D(p)$,
$$
       K_2(x)^{-1}\le 2^{-\min(n,3q)}
                   +p^{-1}\exp(A\ln p/\ln\ln p).                     \tag{3}
$$
In particular $|S_n(x)|\ge K_2(x)\ge p^{1-O(1/\ln\ln p)}$ when $q\ge n/3$. The exponent is also $1-o(1)$ if $q/n\to1/3$ from below. Since $K_2(b)\le |S_n(b)|$, an observed small ordinary support at the powered mark suffices.

The density-one averaged inverse at $b=x^q$ supplies one monic irreducible unit polynomial $P$ vanishing at $b$, with $\deg P<n$ and $M(P)<38/25$. It includes cyclotomic polynomials. There are at most $\exp(C n/\ln n)$ candidates on the dyad. The inverse and this count are the only extra inputs to (3). [Inverse bound and the explicit measure cutoff](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support) · [Bounded-measure polynomial count](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

If $P$ is nontorsion, its degree $d$ is at least three. A quadratic nontorsion unit has measure at least $\phi>38/25$, by considering its integral trace and norm $\pm1$. For $\beta$ a root, $P(T^q)$ is irreducible. Indeed a $q$-th root of $\beta$ of relative degree below $q$ would give a unit $\gamma$ in $\mathbb Q(\beta)$ with $H(\gamma)=H(\beta)/q$ by the preceding norm argument, again contradicting Dobrowolski uniformly. Thus the irreducible polynomial marked at $x$ has degree $dq\ge3q$. In the cyclotomic case factor $P(T^q)$ over the rationals and take a factor $F=\Phi_j$ marked at $x$. Since $\mathrm{ord}_p(x)\mid j$ and $\mathrm{ord}_p(x)>n^2$, we have $\varphi(j)>n$ for large $n$. In both cases there is a monic irreducible $F$ reducing to zero at $x$ of degree at least $\min(n,3q)$, degree at most $n^2$, and Mahler measure at most $38/25$.

Over the rationals, the fair collision probability modulo $F$ is at most $2^{-\min(n,3q)}$, by conditioning on all but the first $\min(n,3q)$ bits of one word. For every nonzero difference $W$ coprime to $F$, its nonzero resultant with $F$ has log absolute value at most $n^2\ln n+n\ln(38/25)$. Include all irreducible factors of all the $P(T^q)$ among the candidate labels. Their number is $\exp(C' n/\ln n)$, since there are only polynomially many choices per $P$. Averaging over differences and summing over labels gives total expected charge $\exp(C'' n/\ln n)$ on a dyad. Markov at threshold $p^{-1}\exp(A\ln p/\ln\ln p)$ with $A$ sufficiently large removes $o(2^n/n)$ primes. The uncharged differences agree with their native collision test at the chosen factor, proving (3).

Fix $1/4<c<1/3$ and choose any prime stride $q=q(n)$ with $q/n\to c$. On a set of primes of relative density $2/3$ there are $x$ of order above $n^2$ with
$$
 |S_n(x^q)|\le p^{\log_2\theta+o(1)}<D(p),\qquad
 |S_n(x)|\le 2^n(7/8)^{n-3q}
      =p^{1-(1-3c)\log_2(8/7)+o(1)},
$$
where $\theta$ is the real root of $T^3-T-1$. The cubic has Galois group $S_3$ and a root at a density $2/3$ of primes. Its reductions $b$ have order above $n^2$ off a density-zero set by the same norm product, and a unique $q$-th root $x$ off the same Brun–Titchmarsh exception as before. The conjugate-box count gives $|S_n(b)|\ll n^{O(1)}\theta^n$ since the other two conjugates of $\theta$ are inside the unit circle. Here $\theta<\sqrt2$. The $n-3q$ residue classes of length four each attain at most fourteen distinct sums: $1+b=b^3$ produces two collisions, according to the independent choice of the digit at $b^2$. Multiplying the lane bounds proves the claim. In fact equality up to a relative $o(1)$ holds for the original support by the uniform-representative calculation above applied to this fixed cubic. Its first three powers are independent, and the only nonzero signed differences on four sites are the cubic and its negative, so fourteen is the exact native count. This family excludes every fixed linear threshold below $1/3$ for the near-full conclusion in (3). [Plastic reductions, density and binary supports](short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#an-explicit-exponent-for-a-relation-between-the-first-two-sums)

The ordinary-binary statement in Theorem 4(c) asks that for every $\epsilon>0$ there exist $\delta>0$ such that the number of $\delta$-bad primes up to $X$ is $O_\epsilon(X^\epsilon)$. Badness uses the single original multiplier, the order cutoff and the widths in that theorem. Inequality (1) still permits a small ordinary support at $x$ accompanied by nearly full support at $x^q$ for every tested stride. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363)
