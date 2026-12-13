# How accurately four balanced subsets can agree near roots of unity

Take the four disjoint labeled subsets $A,B,C,D$ in the balanced prime test, each of size $m/16$, at widths divisible by $32$. Write $P(X)=A(X)-B(X)$, $Q(X)=C(X)-D(X)$, where $A(X)=\sum_{i\in A}X^i$ and likewise for the other labels. Fix a positive integer $t$ and a real $K>0$. There are arbitrarily large permitted widths $m$ at which a fraction at least

```math
                          \exp[-C_t m/\log\log m]
```

of all balanced configurations has both polynomials divisible by $(X^t-1)^R$, with $R\ge c_t\sqrt{m/\log m}/\log\log m$. The same configurations satisfy

```math
 \sup_{\substack{\zeta^t=1\\ |z-\zeta|\le K/m}}\max(|P(z)|,|Q(z)|)
        \ \le\ \exp[-c_{t,K}\sqrt{m\log m}/\log\log m].                  \qquad (1)
```

These disks can contain expanding conjugates of a genuine nontorsion unit of degree at most $m$. For the explicit units below, the probability that the two polynomials vanish exactly at any scalar reduction at one random $m$-bit prime is at most $e^{-cm}$, even allowing every multiplicative order. Thus unusually high multiplicity and subexponentially fine agreement near these conjugates occur far more often than a true modular return at this family. A test that uses only a lower threshold on the number of real sign changes also passes these configurations up to threshold $R$, by Descartes' rule of signs at the positive root $1$.

## Matching the derivatives while retaining many configurations

Start with $N$ positions. Put $L=\log\log(3N)$, $R=\lfloor\sqrt{N/\log(2N)}/L\rfloor$ and $v=1/4+2\eta$ with $\eta=A_t/L$. The constant $A_t$ will be fixed and $N$ is sufficiently large to have $v<1/2$. Assign each site an independent fair color, red or blue. Independently take two Bernoulli-$`b`$ digits there, with $b$ satisfying $2b(1-b)=v$. The positive and negative differences on red sites give labels $A,B$, and those on blue sites give $C,D$. The resulting labels at each site have probabilities $v/4$ each and the zero label has probability $1-v$.

Fix the colors and consider one of the two Bernoulli words with bits $e_i$. For each color, each residue $a\bmod t$, and $0\le j<R$, record

```math
               \sum_{i\equiv a\ ({\rm mod}\ t)}
                    {\lfloor i/t\rfloor\choose j}e_i
```

over sites of that color. This integer coordinate lies between $0$ and $N^{j+1}$. The entire record takes at most $\exp[C_t R^2\log(2N)]$ values, uniformly in the fixed colors. The two independent words have identical records with probability at least the reciprocal of this number, by Cauchy–Schwarz. On a match, the residue polynomials in the decomposition $P(X)=\sum_{a<t}X^a P_a(X^t)$ have their first $R$ Taylor coefficients at $1$ equal to zero, and the same holds for $Q$. Thus $(X^t-1)^R$ divides both differences. In particular the numbers of positive and negative labels agree separately within each color.

The total occupied size $k$ is binomial with parameters $N,v$ before conditioning. The probability that $|k-vN|>\eta N$ is at most $2e^{-2\eta^2N}$. For large enough fixed $A_t$, this is less than half the lower bound just proved for matching records. A single four-label count vector in the retained interval supports a family $\mathcal F$ of successful configurations of total probability at least $e^{-C'_t N/L^2}/(N+1)^4$. Write $h(v)=-v\log v-(1-v)\log(1-v)$ and $f(v)=h(v)+v\log4$. Each configuration in this type has probability $(v/4)^k(1-v)^{N-k}=\exp[-N f(v)+O(\eta N)]$. Hence

```math
 \log|\mathcal F|\ge N f(v)-O_t(N/L),\qquad
            1/4+\eta\le k/N\le1/4+3\eta .                                \qquad (2)
```

Take four independent choices from $\mathcal F$. On the four consecutive blocks apply respectively zero, one, two and three powers of the cycle $A\mapsto C\mapsto B\mapsto D\mapsto A$. This preserves divisibility of both differences. Concatenating and then padding with zeros to $m=16k$ preserves it again. There is room to pad by (2), and each label now occurs exactly $k=m/16$ times. The sizes of the two signed colors were even in every successful original block, so $k$ is even and $32\mid m$. The construction is injective. The total number of balanced configurations at $m$ is at most $e^{m f(1/4)}$. Since $m=4N+O_t(N/L)$, (2) proves the asserted probability bound.

For each $\zeta^t=1$, the first $R$ Taylor coefficients of both final polynomials at $\zeta$ vanish. The absolute value of each later coefficient of order $j$ is bounded by $m\binom mj$. For $|z-\zeta|\le K/m$ the tail is therefore at most $m\sum_{j\ge R}K^j/j!\le m e^K K^R/R!$. This proves (1). The widths obtained from $N$ tend to infinity, although this construction does not prescribe their exact values in advance.

## The exact test at nearby algebraic conjugates

Let $q$ be the largest power of two at most $m/2$, so $m/4<q\le m/2$. Set $\phi=(1+\sqrt5)/2$ and $\beta=\phi^{1/q}$. Its minimal polynomial $F_q=X^{2q}-X^q-1$ has measure $\phi$. Indeed at $q=1$ the norm of $\phi$ is $-1$. At each subsequent square-root step the field norm of the preceding radical is $-1$ by its monic even-degree minimal polynomial with constant term $-1$. It cannot be a square in that field, so adjoining its square root doubles the degree. Its $q$ expanding conjugates include $\beta e^{2\pi i j/q}$ for $0\le j<q$. For every $\zeta^t=1$ one such conjugate is within $O(1/m)$ of $\zeta$, with an absolute constant, by rounding its argument and using $\log\beta=(\log\phi)/q$. Taking $K$ larger than that constant tests these actual algebraic conjugates in (1).

At individually prescribed conjugates the accuracy can be much stronger. Take the initial $N$ through powers of two and fix $q=2N$ before sampling. For each $N$, select any conjugates $z_j$ of $F_q$ and tolerances $0<\epsilon_j\le1$ subject to the single total budget

```math
              B_N=\sum_j (\log(2N)+\log(1/\epsilon_j))=o(N).
```

There are permitted final widths $m=4N+o(N)$ where a fraction $e^{-o(m)}$ of balanced configurations satisfies (1) and also $|P(z_j)|,|Q(z_j)|\le\epsilon_j$ at every prescribed conjugate. To see this, append to the earlier record the real and imaginary parts of the two single-color sums at each $z_j$, rounded down to a mesh of width $\epsilon_j/16$. Each sum has absolute value at most $N\phi^{1/2}$, so the extra log count is $O(B_N)$. Before sampling take $\eta=A_t\sqrt{L^{-2}+B_N/N}$, maintaining $v=1/4+2\eta$. The collision and concentration proof works with log probability loss $O_t(N/L^2+B_N)$ in finding the common type and $O_t(N\eta)$ for the balanced configuration fraction. On a record match, each complex single-color difference has modulus at most $\sqrt2\epsilon_j/16$. Cycling the four equal-type blocks interchanges the two differences and possibly changes their signs. The sum of their four translation multipliers in absolute value is at most $1+\phi^{1/2}+\phi+\phi^{3/2}<8$. This yields the claimed tolerances after concatenation. The original derivative records are retained and $q$ is still the largest power of two at most $m/2$. In particular for any prescribed $a_m=o(m)$ one can test a fixed number of these actual conjugates to absolute precision $e^{-a_m}$: use $\epsilon_j=\exp[-\max_{4N\le u\le5N}\max(0,a_u)]$ before the width is chosen.

The same construction allows additional prescribed finite-field tests $(p_i,x_i)$ with $\sum_i\log p_i=o(N)$, including scalar roots of this unit when available. Record each of the two single-color sums at $x_i$ modulo $p_i$. This adds at most $2\sum_i\log p_i$ to the log count and equality of records gives exact zero in each field. Rotation, translation and padding preserve those zeros as well.

The low-degree case permits the same pointwise conclusion. Choose any power $q=q(N)$ of two tending to infinity with $q\le2N$, even arbitrarily slowly. At the selected conjugates enlarge the total budget to $\sum_j(\log(2N)+N/q+\log(1/\epsilon_j))=o(N)$ and use mesh width $\epsilon_j/(16\phi^{3N/q})$. Each sum now has modulus at most $N\phi^{N/q}$, so the extra cost is still within this budget. A four-block concatenation magnifies errors by at most $4\phi^{3N/q}$. The assertion for arbitrary $e^{-o(m)}$ precision at any fixed number of the true conjugates therefore holds even when the degree is $o(m)$. The uniform disk bound (1) still holds near the roots of unity. The assertion that those disks themselves contain expanding conjugates used $q\asymp m$.

There is also a fixed-field version. At every nonexpanding conjugate of any one fixed nontorsion unit the single-color sums have modulus at most $N$ and translations have modulus at most one. Thus one can include **all** these conjugates to any $e^{-o(m)}$ absolute accuracy on the same $e^{-o(m)}$ fraction of balanced configurations. For a fixed Salem number this tests its real contracting conjugate and every neutral conjugate simultaneously. Its exact native probability is exponentially small: choose an expanding conjugate of modulus $\rho>1$ and a fixed positive integer $s$ with $\rho^s>2$. For each color separately some residue class modulo $s$ contains at least the fraction $1/s$ of that color's occupied sites. The powers in that residue have strictly superincreasing moduli, so distinct signings give distinct values. Conditional on the colored support the probability of an exact return is at most $2^{-|J|/s}$, before imposing balanced signs. Conditioning a uniform quarter-size support with independent color and sign marks on balanced labels costs only $O(m^{3/2})$ by Stirling's bounds.

For a degree-$`d`$ Salem number $\alpha$ with $H=\log\alpha$, one can compare the required precision with the elementary norm threshold. For $V=P$ or $Q$, if all $d-1$ nonexpanding values satisfy $|V(\sigma\alpha)|\le e^{-a m}$ then $|N(V(\alpha))|\le m e^{(m-1)H-(d-1)am}$. When $(d-1)a>H$, this forces exact vanishing at all sufficiently large widths. The subexponential-precision construction covers the endpoint $a=0$ in exponential scale; it does not determine the optimal positive threshold.

A native return in both colors implies that no residue class of positions modulo $q$ contains exactly one occupied site. Indeed $1,\beta,\ldots,\beta^{q-1}$ are independent over $\mathbb Q(\phi)$, so each residue class must give a vanishing sum of powers of $\phi$ in each color. A single signed term cannot vanish. Under independent site labels of probabilities $1/16$ each and zero probability $3/4$, these columns of two, three or four sites are independent. Their singleton probabilities are at least $3/8$, so the joint return probability is at most $(5/8)^q$. Conditioning on exactly $m/16$ copies of each label costs $O(m^2)$ by the multinomial formula and Stirling's bounds.

For the general $q$ including $q=o(m)$ there is a uniform bound. Condition on the colored support of total size $m/4$ before balancing its signs and colors. Within each residue class modulo $q$ and each color, choose a parity of the compressed exponent $\lfloor i/q\rfloor$ that contains at least half its occupied sites. The moduli of the corresponding powers of $\phi$ grow by successive factors of at least $\phi^2>2$. The chosen signs therefore give distinct values in that residue and color. Independence over $\mathbb Q(\phi)$ across residues gives joint return probability at most $2^{-m/8}$. Imposing balanced labels costs only $O(m^{3/2})$ as above.

These same candidate factors have eligible roots on a fixed positive fraction of the primes, uniformly in $q$. For primes $p\equiv 3\pmod4$ where $5$ is a nonzero square, the two distinct roots of $Y^2-Y-1$ have product $-1$, so exactly one is a square. Since the power of two dividing $p-1$ is exactly two, every square is a $`q`$th power in $\mathbb F_p^\times$. This supplies a root of $F_q$. Such primes occupy two reduced residue classes out of eight modulo $20$ ($11$ and $19$), hence have asymptotic dyadic density $1/4$ by the prime number theorem in arithmetic progressions. Apart from primes dividing $\prod_{j\le m^{4/3}}N_{\mathbb Q(\sqrt5)/\mathbb Q}(\phi^j-1)$, neither quadratic root can have order at most $m^{4/3}$. The log absolute product is $O(m^{8/3})$ since each factor has absolute value at most $4\phi^j$. The exceptional fraction in the $m$-bit dyad tends to zero. The order of a $`q`$th root is at least that of its $`q`$th power.

Finally take a uniform prime $p\in[2^{m-1},2^m)$ independently. Whenever $F_q$ fails to divide one of $P,Q$, choose such a polynomial $V$. Any prime where they share a scalar root divides the nonzero integer $`\mathop{\mathrm{Res}}(F_q,V)`$, of absolute value at most $m^{2q}\phi^{m-1}$. The sum of the log weights of these primes is $O(m\log m)$ and the dyad contains $\gg 2^m/m$ primes. Uniformly over all balanced configurations, the accidental-root probability in this case is $`O(m\log m\,2^{-m})`$. Consequently

```math
 \Pr\{\exists x\in\mathbb F_p:F_q(x)=P(x)=Q(x)=0\}
       \ \le\ C m^{3/2}2^{-m/8}+C m\log m\,2^{-m}.
```

Even conditional on the high-multiplicity event above, the probability of an exact root at this family stays exponentially small in $m$. The estimate leaves open roots coming from other nontorsion factors. [Balanced prime test](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md#four-disjoint-subsets-of-exactly-the-same-size)

## Two distinct real sign changes closer than the prescribed resolution

For every positive sequence $a_m=o(m)$ there are arbitrarily large permitted widths with a fraction $e^{-o(m)}$ of balanced configurations having the following property. At a genuine positive nontorsion unit $\beta=\phi^{1/q}$ of degree $2q\asymp m^{3/4}$, the two differences each have exactly one zero in a common disk of radius at most $e^{-a_m}$ centered at $\beta$. Both zeros are real and simple. The zero of $P$ lies strictly to the left of $\beta$ and the zero of $Q$ strictly to its right. Thus both polynomials change sign on the real diameter, and there is no common real or complex zero in the disk.

Take $N$ a power of two, choose a power of two $q\in[N^{3/4}/2,N^{3/4}]$, and put $a=\sqrt N+\max_{4N\le j\le5N}a_j$, $\tau=e^{-a}$. In the matching-record construction add to each word and color its real value and first derivative at $\beta$. Round to a mesh of width $\tau^3 e^{-10N/q}N^{-3}$. These four coordinates have log count $O(a+N/q+\log N)=o(N)$, since their original absolute sizes are at most $N^2\phi^{N/q}$. Use the same enlarged $\eta$ as for pointwise tests with this extra log count. Four-block cycling, polynomial translation and its derivative multiply the errors by at most $C N\phi^{3N/q}$. At the old balanced width $m_0=16k$, the resulting family of probability $e^{-o(m_0)}$ thus has $|V(\beta)|,|V'(\beta)|\le\tau^2$ for $V=P,Q$. Its positions beyond $4N$ are empty, and $m_0-4N\ge16\eta N$.

For either single-color difference, the fraction vanishing exactly at $\beta$ among all balanced configurations is $`O(\sqrt{m_0}\,2^{-m_0/16})`$. Indeed first fix that color's $m_0/8$ occupied positions, then assign independent fair signs and pay only $O(\sqrt{m_0})$ to balance them. In each residue modulo $q$, retaining the more populated parity of its compressed exponents gives at least half of these positions with distinct signing values, as above. Delete those configurations where either value vanishes. Exchange $A,B$ and $C,D$ independently if necessary so that the old $P(\beta)>0$ and the old $Q(\beta)<0$. The old sizes agree separately in each pair, and each output has at most four preimages. All indicated size, error and counting bounds are preserved.

Use the signed polynomial $D(X)=(X-1)(X^{2q}-X^q-1)$ in the spare suffix. It has three positive and three negative distinct terms for $q>1$. Plant two translates in the first color and two in the second, using shifts $4N,4N+3,4N+6,4N+9$. Their supports are mutually disjoint for sufficiently large $q$ and lie in the spare suffix, since $2q+11=o(N/\log\log N)$. Pad to $m=16(k+6)=m_0+96$. Each label has gained six positions, so $m$ is permitted and the configuration is balanced. The modified configuration determines the old one. Changing the width by $96$ changes the log total balanced count by $O(\log m)$, preserving a fraction $e^{-o(m)}$.

The planting leaves the values at $\beta$ unchanged. Each planted translate $X^sD(X)$ has positive derivative $\beta^s(\beta-1)q\beta^{q-1}(2\phi-1)$ there, bounded away from zero because $q(\beta-1)\to\log\phi$. For each final $V=P,Q$ we have $V'(\beta)\ge c>0$, $0<|V(\beta)|\le\tau^2$. On the closed disk of radius $\tau$ the crude coefficient bound gives

```math
          \sup |V''|\le C m^3(\beta+\tau)^m
                     \le \exp[C(N/q+\log N)].
```

On the circle the constant and quadratic Taylor remainder thus sum in modulus to $o(\tau)$, strictly less than $|V'(\beta)(z-\beta)|$. Rouché's theorem gives exactly one zero counted with multiplicity in the disk. The two real endpoints have opposite signs, and the signs at the center were fixed oppositely, so the zeros are real, on the asserted sides, and distinct. Finally $4N\le m\le5N$ for large $N$, hence $\tau\le e^{-a_m}$. This argument addresses a real sign-change or complex single-zero test on the specified disk. The common root condition of the prime problem quantifies over all eligible multipliers.

The actual algebraic root isolated for $P$ has an irreducible monic factor $F_P$ of $P$ up to leading sign and monomial. Both isolated roots exceed one because $\tau=o(1/q)$ and $\beta-1\asymp1/q$. They are nontorsion algebraic units since both extreme nonzero coefficients of each signed polynomial have absolute value one. The factor $F_P$ cannot divide $Q$, as otherwise the disk would contain a common zero. Thus any prime where an $F_P$ root reduces to a common scalar zero of $P,Q$ divides the nonzero integer $`\mathop{\mathrm{Res}}(F_P,Q)`$. Its absolute value is at most $m^{\deg F_P}M(F_P)^{m-1}$, with $M(F_P)\le M(P)\le\sqrt m$ by the coefficient two-norm bound. The same argument exchanges $P$ and $Q$. Consequently, on **every** configuration in the constructed family the conditional probability that either of the two isolated factors supplies the prime-test multiplier is $`O(m\log m\,2^{-m})`$. This permits even accidental coincidences at reductions of the actual isolated roots, regardless of their orders.

Both isolated factors can also be required to have degree at least $m/g(m)$ for any prescribed function $g(m)\to\infty$. For either isolated root $\xi$ and its monic factor $F$ of degree $d$, the nonzero algebraic integer $F_q(\xi)$ has modulus at most $Cq\tau$, by the derivative bound on the interval from $\beta$ to $\xi$. It is nonzero since $F=F_q$ would give exact vanishing at $\beta$. At the other embeddings use $|F_q(z)|\le3\max(1,|z|)^{2q}$ and $M(F)\le\sqrt m$. Multiplication gives

```math
         1\le |N(F_q(\xi))|\le Cq e^{-a}3^{d-1}m^q .
```

In choosing $a$ above, add $2q\log(5N)+2\log(3)\max_{4N\le j\le5N} j/g(j)$. This addition is still $o(N)$, preserves the lower bound on the family size, and forces the stated degree for both factors.
