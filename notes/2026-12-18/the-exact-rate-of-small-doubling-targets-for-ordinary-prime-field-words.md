# The exact rate of small-doubling targets for ordinary prime-field words

For a prime $p$ and $x\in\mathbb F_p^\times$, let $W_j(x)=\sum_{i=0}^{j-1}B_ix^i$ with independent fair bits. Fix any set $\mathcal P$ of natural density one among the primes, including the choice of all primes. Given $K_j\ge1$ and $0<\rho_j\le1$, let $L_j$ be the smallest cardinality of a set $A\subseteq\mathbb F_p$ such that

~~~math
  2^{j-1}\lt p<2^j,\qquad p\in\mathcal P,\qquad
  \mathop{\mathrm{ord}}_p(x)\ge j^2,\qquad
  |A+A|\le K_j|A|,\qquad \Pr(W_j(x)\in A)\ge\rho_j .
~~~

The minimum is over all such $p,x,A$. Put $z_j=\ln(2K_j)$ and $U_j=1+\ln(1/\rho_j)+z_j^6\ln(2+z_j)$. If $K_j\to\infty$ and $U_j=o(j/\ln j)$, then $L_j$ exists for every sufficiently large $j$, and

~~~math
              \lim_{j\to\infty}\frac{\ln L_j}{j}
               = h,\qquad
         h=\inf_{\alpha}\ln M(\alpha),                                  \tag{1}
~~~

where $\alpha$ ranges over nontorsion algebraic units and $M$ is the multiplicative Mahler measure of the minimal polynomial. This includes $K_j=\exp(j^{1/7})$, $\rho_j=\exp(-j^{9/10})$. The same limit holds for $K_j=\ln(2j)$ and $\rho_j=1/j$, and for $K_j=\ln(2j)$ with $A$ required to contain every binary sum. Thus any positive lower bound for the limiting exponent in even one of these finite optimization problems proves $h>0$. The value's positivity remains open.

The lower estimate holds at **every prime**, uniformly for $j\le\lceil\log_2p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge j`$. It also gives an unconditional rate. For each fixed $c>0$, at all sufficiently large $j$ every target satisfying the doubling and mass hypotheses with $\ln K_j+\ln(1/\rho_j)\le(\ln j)^c$ has

~~~math
         \ln|A|\gg_c j\left(\frac{\ln\ln\ln j}{\ln\ln j}\right)^3.       \tag{2}
~~~

## A progression retaining part of the mass

Write $K=K_j$, $\rho=\rho_j$, $z=z_j$ and $U=U_j$. It is enough to treat $\ln|A|\le j/4$ because the degree-ten Salem unit of measure $1.17628\ldots$ gives $h<1/4$. Apply Sanders's theorem to the pair $A,A$. It gives a proper symmetric coset progression $D\subseteq 2A-2A$ of rank $r=O(z^6)$ and size at least $|A|\exp(-Cz^6\ln(2+z))$. The Plünnecke–Ruzsa inequalities give $|2A-2A|\le K^4|A|$ and $|3A-2A|\le K^5|A|$. The first bound is smaller than $p$ for all sufficiently large $j$, by $\ln p\ge(j-1)\ln2$. The subgroup of $D$ is therefore trivial. Its parameter volume $V=|D|$ satisfies $\ln V\le\ln|A|+4\ln K$. [Sanders, Theorem 1.1](https://msp.org/apde/2012/5-3/apde-v5-n3-p05-s.pdf#page=2) · [Petridis, Plünnecke–Ruzsa inequalities](https://arxiv.org/abs/1101.3507) · [Degree-ten benchmark](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3)

Sum $\Pr(W_j(x)\in A\cap(t+D))$ over $t\in A-D$. Each successful endpoint is counted $|D|$ times, and $|A-D|\le |3A-2A|$. Some translated progression $Q=t+D$ therefore has hit probability $\eta\ge\rho |D|/(K^5|A|)$, so $\ln(1/\eta)=O(U)$. This selects a single translate even when the word measure is far from uniform on its support.

## Lifting a nearly full prefix at the same prime

Select a maximal list of sites whose distinct binary words have sums separated modulo $Q-Q$, meaning that their differences lie outside $Q-Q$. Freezing the other bits shows that its length $s$ satisfies $2^{-s}\ge\eta$. Maximality puts every site value in the signed span of those $s$ powers plus $Q-Q$. Write $v=s+r+1=O(U)=o(j/\ln j)$. If $L_t$ are the side lengths of $Q$, partition each of the $s$ selected phase coordinates into $\lceil p^{1/(3v)}\rceil$ equal arcs and generator coordinate $t$ into $\lceil L_t p^{1/(3v)}\rceil$ equal arcs. The coordinates of a scalar $\lambda$ are the residues of its multiples of these powers and generators, divided by $p$ in $\mathbb R/\mathbb Z$. There are at most $2^v V p^{1/3}<p$ product cells. Subtracting two scalars in the same cell gives a nonzero $\lambda$ with integer readings

~~~math
                  y_i\equiv\lambda x^i\bmod p,\qquad
              |y_i|\le vp^{1-1/(3v)}\le p\exp[-\ln p/(4v)]
                       \qquad(0\le i\lt j).
~~~

Indeed the signed-span and generator errors sum to at most $v p^{-1/(3v)}$ in the circle, and $v\ln(2v)=o(\ln p)$. Put $a=12v$. The consecutive rows $(y_i,\ldots,y_{i+a})$ form an integer matrix of rank one modulo $p$. Its square minors of size $a+1$ are divisible by $p^a$, by subtracting integer multiples of a pivot row modulo $p$. Their absolute values are at most $(a+1)!(p\exp[-\ln p/(4v)])^{a+1}<p^a$. This gives a rational recurrence of order at most $a$. After trimming zero ends, extend it in both directions to a rational sequence agreeing with a consecutive segment of at least $j-a$ original readings. Its primitive integral minimal annihilator $G$ has positive degree at most $a$. On the agreement segment its recurrence gives $G(x)=0\bmod p$. [Intermediate-width recurrence construction](logarithmic-occupation-of-bounded-doubling-targets-at-every-binary-width.md#recovering-a-low-degree-unit-at-an-intermediate-width)

Put $\ell=j-3a$. Uniformly for integers $1\le R\le\sqrt j$, every integer polynomial $F$ of degree less than $\ell$ and coefficient magnitudes at most $R$ with $F(x)=0$ is divisible by $G$ over $\mathbb Q$. Indeed $Rj\max_i|y_i|<p$ because $\ln p/v\gg\ln j$ with ratio tending to infinity. At least $a$ consecutive readings of $F$ applied to the extended sequence are therefore multiples of $p$ of magnitude less than $p$. These zeros propagate under the recurrence. Minimality of $G$ proves the divisibility.

A nonzero signed binary difference vanishes at $x$ through width $\ell$. Otherwise freezing the remaining digits would give $\Pr(W_j(x)\in A)\le |A|2^{-\ell}<\rho$. Take a primitive irreducible factor $P$ of $G$ marked by $P(x)=0\bmod p$. Divisibility of the signed difference implies that $P$ is monic up to sign with unit constant term, since $x\ne0$ excludes the factor $T$. A cyclotomic conductor $t$ would satisfy $`t\ge\mathop{\mathrm{ord}}_p(x)\ge j`$ and $\deg P=\varphi(t)\ge t/(1+\log_2 t)\gg j/\ln j$, contradicting $\deg P\le a=o(j/\ln j)$. The totient bound follows by ordering distinct prime divisors, of which the $`i`$th is at least $i+1$. Thus the polynomial supplies a nontorsion unit $\alpha$. All the bounded-coefficient modular collisions just described are also equalities at $\alpha$.

## The collision inequality

Freeze the final $j-\ell$ bits so that the initial block hits a fixed translate of $D$ with probability at least $\eta$. The sum of $R$ independent copies of this initial block hits the corresponding sum of translates with probability at least $\eta^R$. The latter set has size at most $R^r V$ by its generator coordinates. Cauchy–Schwarz makes the collision probability of the sum at least $\eta^{2R}/(R^r V)$. Its digits are independent binomials with parameters $R,1/2$. The difference between two realizations has coefficients bounded by $R$, so its collision probability is at most that of the corresponding binomial sum at $\alpha$.

For $u\ge0$ set

~~~math
       B_R(u)=4^{-R}\sum_{k=-R}^R\binom{2R}{R+k}
                                      \exp[-u k^2/(R+1)] .
~~~

The width-independent binomial collision inequality bounds the native probability by $B_R(M(\alpha)^2-1)^\ell$. Hence for every integer $1\le R\le\sqrt j$,

~~~math
       \ln|A|\ge\ell[-\ln B_R(M(\alpha)^2-1)]
                  -2R\ln(1/\eta)-r\ln R-4\ln K .                       \tag{3}
~~~

By monotonicity the same estimate holds with $M(\alpha)$ replaced by $e^h$. On any bounded interval of $u$ we have $B_R(u)=(1+u)^{-1/2}+O(1/R)$. Take $R=\lfloor\sqrt{j/U}\rfloor$. It tends to infinity, $RU=o(j)$ and $r\ln R=o(j)$, while $\ell/j\to1$. Equation (3) proves $\ln|A|\ge jh-o(j)$ uniformly at every eligible prime. [Binomial collision inequality (1) and its limit (4)](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md)

For (2) the degree of this individual $P$ is at most $a=O(U)\le(\ln j)^{O_c(1)}$. Dobrowolski's lower bound in the explicit version of Voutier gives $\min(1,\ln M(\alpha))\gg_c(\ln\ln\ln j/\ln\ln j)^3$ by eventual monotonicity, with the bounded degrees absorbed into the constant. For $R=1$ we have $B_1(u)=(1+e^{-u/2})/2$, so $-\ln B_1(e^{2H}-1)\gg\min(1,H)$ for all $H\ge0$. Use (3) with this $R$ and absorb the polylogarithmic losses to obtain (2). [Voutier, explicit degree-dependent height bound](https://arxiv.org/abs/1211.3110)

## Matching upper bound at every sufficiently large width

Fix any nontorsion unit $\alpha$ of degree $d$. In the real Minkowski space of $\mathbb Q(\alpha)$ let $\Lambda$ be the image of its ring of integers. At each archimedean place use the interval or complex disc of radius $j\max(1,|\sigma\alpha|)^{j-1}$. Their product $D_j$ is centrally symmetric and convex. Every native width-$`j`$ binary endpoint belongs to $E_j=D_j\cap\Lambda$. It has at most $(1+2jM(\alpha)^{(j-1)/d})^d$ points. Indeed rescale the embedding coordinates to make each radius $jM(\alpha)^{(j-1)/d}$. The product of scale factors is one with complex coordinates counted twice. The nonzero integral norm of each lattice difference forces its scaled supremum norm to be at least one. Disjoint balls of radius $1/2$ in this norm give the stated count.

Choose a maximal list $T\subseteq 2D_j\cap\Lambda$ with pairwise differences outside $D_j$. The translates of $D_j/2$ about these centers have disjoint interiors and fit in $5D_j/2$, giving $|T|\le 5^d$ by volume. Maximality gives $E_j+E_j\subseteq T+E_j$. Under reduction at any degree-one prime above $p$, the image $A$ of $E_j$ thus contains the entire binary support and satisfies

~~~math
                |A+A|\le 5^d |A|,\qquad
                \ln|A|\le (j-1)\ln M(\alpha)+O_d(\ln(2j)).
~~~

At all sufficiently large $j$, the dyad $(2^{j-1},2^j)$ contains $\gg_\alpha 2^j/j$ primes splitting completely in the normal closure, by Chebotarev's theorem for this fixed field. Discarding primes outside $\mathcal P$ costs $o(2^j/j)$ by relative natural density one and the prime number theorem. A prime at which any reduction has order less than $j^2$ divides the nonzero integer $\prod_{1\le k<j^2}N(\alpha^k-1)$. Its log absolute value is $O_\alpha(j^4)$ since $|N(\alpha^k-1)|\le 2^d M(\alpha)^k$. Thus at most $O_\alpha(j^3)$ primes of the dyad are excluded by order. This leaves an admissible multiplier at each sufficiently large $j$. Since $K_j\to\infty$, eventually $K_j\ge5^d$. Taking the upper limit first for fixed $\alpha$ and then the infimum over all units proves (1). [Chebotarev and the native word transfer in dyadic intervals](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md#sharpness-of-the-limiting-constant)

## The exact logarithmic occupation constant

For an integer $L\ge2$ let $`V_*(L)`$ be the supremum of $\sum_{j=1}^n\Pr(W_j(x)\in A)$ over primes $p$, $n=\lceil\log_2p\rceil$, multipliers of order at least $n$, and nonempty sets satisfying $|A|\le L$ and $|A+A|\le\ln(2L)|A|$. Then, with $1/0=+\infty$,

~~~math
                          \lim_{L\to\infty}\frac{V_*(L)}{\ln L}
                                  =\frac{1}{h}.                         \tag{4}
~~~

For the lower bound fix a nontorsion unit of log measure $H>0$ and put $m=\lfloor(1-\epsilon)\ln L/H\rfloor$, with $0<\epsilon<1$. The native lattice target constructed above has at most $L$ points for large $L$ and its doubling cover uses at most $5^d\le\ln(2L)$ translates. At any eligible reduction with $n\ge m$, its image contains every prefix endpoint through $m$, since zeros can be appended to each shorter word. The prime-dyad construction supplies such a reduction. The total occupation is at least $m$. Letting $\epsilon$ decrease to zero and $H$ decrease to $h$ proves the lower bound, including divergence when $h=0$.

If $h>0$, fix $c>1/h$. For all sufficiently large $L$ and all admissible choices the hit probability is less than $j^{-2}$ at every $c\ln L\le j\le n$. Otherwise take a sequence of contrary examples. There $K\le\ln(2L)=O_c(j)$ and $\ln(1/\rho)\le2\ln j$, so the all-prime lower estimate gives $\liminf\ln|A|/j\ge h$. This contradicts $\ln|A|/j\le 1/c<h$. Thus $`V_*(L)\le c\ln L+O(1)`$, which proves (4). The same argument allows any growing doubling cap satisfying $[\ln(2K(L))]^6\ln(2+\ln(2K(L)))=o(\ln L/\ln\ln L)$. At a fixed cap the earlier theorem already bounds occupation by a cap-dependent constant times $\ln(2L)$. [Bounded-doubling occupation](logarithmic-occupation-of-bounded-doubling-targets-at-every-binary-width.md)

For the full-support version of (1) with $K_j=\ln(2j)$, the proof even bounds the degree of $P$ by $O((\ln\ln j)^6\ln\ln\ln j)$. Consequently the ratio in (2) may there be replaced by $\ln_4 j/\ln_3 j$, where $\ln_m$ denotes the $m$-fold iterated natural logarithm. This still leaves a fixed positive rate to be proved.

## One prime chosen before the target or multiplier

Take all primes for $\mathcal P$. For each sufficiently large $j$ and each prime $p$ in the stated dyad, define $u_j(p)$ as the largest $0\le u\le j$ with this property. Every monic integer polynomial of degree $1\le e\le u$ with coefficients in $`\{-1,0,1\}`$ and nonzero constant term splits into linear factors modulo $p$, allowing repetitions, and each of its roots has multiplicative order at most $2e^2$ or at least $j^2$. Choose $p_j$ to be the least prime maximizing $u_j(p)$. This rule uses only signed polynomials and finite-field arithmetic and is independent of the target, multiplier, mass threshold and Mahler infimum. If $L_j^{(1)}$ is the minimum restricted to $p=p_j$, then $j^{-1}\ln L_j^{(1)}\to h$.

Indeed, fix $u$. The finitely many signed polynomials through degree $u$ split in one fixed number field. The primes splitting completely there occupy a positive proportion of every sufficiently large dyad. A torsion root of degree at most $e$ has order $t\le2e^2$, since $\varphi(t)^2/t\ge1/2$ by its prime-power product (only the factor for $2^1$ is less than one). Its reduction has order dividing $t$. For each nontorsion root, the norm estimate above discards at most $O_u(j^3)$ primes in the dyad at which any reduction has order below $j^2$. Thus some prime has $u_j(p)\ge u$ for every sufficiently large $j$, and $u_j(p_j)\to\infty$.

Fix any nontorsion unit $\alpha$ with $H=\ln M(\alpha)<\ln2$. Its width-$`m`$ native endpoints lie in the lattice target above, of size $\exp(mH+O_\alpha(\ln(2m)))<2^m$ for large $m$. Two distinct words coincide. Subtract them, remove a monomial factor and choose the leading sign to obtain a fixed monic signed polynomial $F$ with nonzero constant coefficient and $F(\alpha)=0$. Write $e=\deg F$. Eventually $u_j(p_j)\ge e$, so the minimal polynomial of $\alpha$ splits modulo $p_j$. Away from the finitely many primes dividing $[\mathcal O_{\mathbb Q(\alpha)}:\mathbb Z[\alpha]]$, evaluation at any such root extends to a degree-one reduction of the ring of integers, since the two orders agree locally. Its order exceeds $2e^2$ once $p_j$ exceeds the absolute value of the nonzero product of the norms $N(\alpha^k-1)$ for $1\le k\le2e^2$. The selection rule then gives order at least $j^2$. The reduced lattice target contains the full support, has doubling at most $5^{\deg\alpha}$ and gives upper rate $H$. Since $h<\ln2$, these units suffice to approach $h$. The uniform all-prime lower estimate gives the reverse inequality.
