# How much common agreement three words can collect over all small primes

Fix $\epsilon>0$. At width $m$ take every prime in $P\le p<2P$, where $P=\lceil(1+\epsilon)m\log m\rceil$. Sample three independent fair binary words $U_0,U_1,U_2$. At each prime use **every** nonzero multiplier where all three subset sums agree. There is no preliminary selection of a set of marks. For each integer $k\ge1$ let $w_k$ be the total of $\log p$ over all these marks of multiplicative order exactly $k$, with one contribution per distinct multiplier. Form

```math
 Z=\sum_{\varphi(k)\lt m}\min\{w_k,\tfrac12\varphi(k)\log m\}
                  +\sum_{\varphi(k)\ge m}w_k .
```

Let $A_m$ be the probability that $Z>(m-1)\log m$. Then

```math
       \lim_{m\to\infty}-m^{-1}\log A_m
                =\inf_\alpha\lambda_3(\alpha).
```

Here $\lambda_3(\alpha)$ is the limiting negative log triple coincidence probability per digit at a fixed nontorsion algebraic unit. A positive uniform exponent in this single score is therefore equivalent to Lehmer's conjecture. The marks counted are allowed to depend on all three completed words. One can compute their score by enumerating primes and multipliers in polynomially many arithmetic operations in $m$. In the first sum one may equivalently take a subset with fractional weights between zero and $\log p$ to attain the smaller of the total observed weight and the stated cap. [Native triple exponent and the Mahler gap](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit) · [Related maximization over prescribed prime readings](the-optimal-three-word-exponent-in-prime-cycles-of-nearly-linear-size.md)

## A deterministic bound on accidental common roots at all primes

For nonzero signed differences $U_1-U_0$ and $U_2-U_0$ remove their initial monomials and normalize signs to give monic $A,B$ of degrees $a,b$. Let $G$ be their monic rational gcd of degree $g$. Write $g_p$ for the gcd degree after coefficient reduction over $\mathbb F_p$. Across **all** primes,

```math
   \sum_p(g_p-g)\log p\le\tfrac12(a+b-g)\log m.
```

Indeed the square integer Sylvester map $(u,v)\mapsto Au+Bv$, $\deg u<b$, $\deg v<a$, has nullity $g$ over the rationals and $g_p$ over $\mathbb F_p$. Each excess dimension at $p$ means an additional nonzero Smith invariant divisible by $p$. The product of all nonzero Smith invariants in absolute value divides any nonzero minor of full rational rank $a+b-g$. Hadamard bounds such a minor because each original shifted signed coefficient column has norm at most $\sqrt m$. This includes constant polynomials, with the empty product equal to one.

Every common scalar root modulo $p$ which is not a root of $G\bmod p$ contributes to $g_p-g$. To see this, divide $A,B$ by $G$ over the integers and reduce; monicity preserves degrees. Thus all accidental scalar roots at all primes together have total weight at most the displayed bound.

Suppose $G$ is entirely cyclotomic, including the possibility $G=1$. For all sufficiently large $m$, the primes here satisfy $p-1\ge m$. If $\Phi_k$ divides $G$, then $\varphi(k)<m$, hence $p\nmid k$ and its reduced roots have exact order $k$. The retained weight coming from any roots of $G$ is therefore at most $g\log(m)/2$. A mark outside $G$ contributes at most its full weight. Adding the two bounds gives $Z\le(a+b)\log(m)/2\le(m-1)\log m$. Consequently every nonzero pair of differences passing the test has a common noncyclotomic irreducible factor. This conclusion is uniform in the choice of all allowed scalar observations and remains valid if any marks are removed.

## The exponential rate

For a fixed logarithmic Mahler measure cutoff $s>0$ the number of monic irreducibles of degree at most $m$ below the cutoff is $\exp(o_s(m))$. For each nontorsion irreducible among them the native triple probability is at most $`e^{-m\lambda_*}`$ where $`\lambda_*=\inf_\alpha\lambda_3(\alpha)`$. Above the cutoff one can expose the first two words. Their nonzero difference has at most $m$ irreducible factors. At each with log measure greater than $s$ the last independent word must hit one specified endpoint, at probability at most $e^{-mI(s)}$ with $`I(s)=v\mathop{\mathrm{arctanh}}(v)-s`$ and $v=\sqrt{1-e^{-2s}}$. A zero first or second difference costs at most $2^{1-m}$. Taking $s=\log3$ makes $`I(s)\ge4/9>2\log(1.18)\ge\lambda_*`$, using the known degree-ten Salem unit for the final inequality. The union bound gives $`\liminf -m^{-1}\log A_m\ge\lambda_*`$. [Bounded-measure catalogue and fixed-factor estimate](the-largest-three-word-return-at-a-fixed-factor-degree.md#the-rate-for-the-isolated-noncyclotomic-statistic)

Conversely fix any nontorsion unit with minimal polynomial $F$, degree $d$, and log measure $H$. The total root weight over the indicated dyad is $(1+o_F(1))P$ by the prime ideal theorem in the fixed field. The weight at roots of order $k$ with $\varphi(k)<m$ is at most $`\log|\mathop{\mathrm{Res}}(F,\Phi_k)|\le(d\log2+H)\varphi(k)`$. This uses distinct prime roots with multiplicity one each and the bound $|\Phi_k(z)|\le2^{\varphi(k)}\max(1,|z|)^{\varphi(k)}$. Eventually each such weight is below its cap, uniformly in $k$. Whenever the three words agree natively they agree at all of these roots. Adding other marks never reduces the score. Thus $A_m\ge\rho_m(F)$ eventually for each fixed $F$. Let $m$ tend to infinity first and then take the infimum over $F$, proving the assertion. [Prime root count and fixed-source transfer](the-optimal-three-word-exponent-in-prime-cycles-of-nearly-linear-size.md#recovering-every-fixed-native-partition-at-these-primes)

The same proof permits at most one chosen agreement per prime if $P=\lceil m(\log m)^2\rceil$ and the score is maximized over those choices after seeing the triple. At any fixed $F$ it suffices to take one root at each prime admitting one. Those primes have positive fixed density, so their weight eventually exceeds $(m-1)\log m$ and still satisfies the same caps.

## The ordinary mean before clipping

The limiting exponent is unchanged if all marks of order below $P^{1/4}$ are discarded. Moreover, if $V_m$ denotes the **unclipped** total weight of simultaneous agreements at the remaining marks, then

```math
             \mathbb E V_m=\log2+o(1).
```

To verify the first assertion, fix a nontorsion source $F$ as above. Every lost prime is a divisor of some nonzero norm of $\alpha^j-1$ at $j\le P^{1/4}$. These norms have logarithms at most $d\log2+jH$. Counting at most $d$ roots at each lost prime, their total weight is $O_F(P^{1/2})=o(P)$. The fixed-source lower proof thus retains its strict margin, and deleting marks only strengthens the deterministic upper proof.

For a retained mark let $b=\lfloor p^{1/5}\rfloor$. Its first $b$ powers are distinct for sufficiently large $m$. Bourgain's character-sum bound on a short geometric progression, applied for example with exponent $1/6$, gives

```math
 \max_{t\ne0}\left|\sum_{j\lt b}e^{2\pi i t x^j/p}\right|=o(b)
```

uniformly in $p,x$. Multiplication by $x^h$ gives the same statement on every translated block. Each summand of the absolute Fourier transform of the independent binary digit law contributes the factor $|\cos(\pi t x^j/p)|$. Its logarithm is at most $-(1-\cos(2\pi t x^j/p))/4$, including vanishing factors by continuity. Thus every complete block costs at most $e^{-b/8}$ for large $m$. Since $b=o(m)$, all nontrivial Fourier coefficients of one marked endpoint are $O(e^{-c m})$, with an absolute $c>0$. Fourier inversion now gives probability $(1+o(1))p^{-2}$ for three independent words to agree at that mark, uniformly. [Geometric progression estimate, Theorem 3.15](https://moore.pims.math.ca/sites/default/files/lecture-notes/Konyagin_Lectures.pdf#page=84)

There are at most $\sum_{j<P^{1/4}}\varphi(j)=O(P^{1/2})$ excluded multipliers at any prime. Linearity of expectation and partial summation of the prime number theorem give

```math
 \mathbb E V_m=(1+o(1))\sum_{P\le p<2P}\frac{\log p}{p}
                  =\log2+o(1).
```

In particular even one such agreement occurs with probability at most $(\log2+o(1))/\log P$. At the cutoff above, a positive answer to Lehmer requires exponential control of a much rarer upper tail of the clipped statistic at $(m-1)\log m$. The individual marginals here are already pointwise uniform to exponentially small error.

## Counting distinct prime fields with a common return

The statistic takes a simpler integer form if the primes may have cubic size. Use every prime $m^3\le p<2m^3$ and every $x$ of multiplicative order greater than $m^{4/3}$. Let $Y_m$ count the pairs $(p,x)$ where the three words have equal endpoints. Let $Y_m'$ count each such prime just once, regardless of the number of agreeing multipliers. Then

```math
 \mathbb E Y_m\sim\frac{\log2}{3\log m},\qquad
 \lim_{m\to\infty}\frac{-\log\Pr(Y_m\ge m)}{m}
 =\lim_{m\to\infty}\frac{-\log\Pr(Y_m'\ge m)}{m}=\lambda_* .
```

Here the test is simply whether at least $m$ prime fields admit a common return at one of their eligible multipliers. No clipping or weighting is needed. Since $Y_m'\le Y_m$, the mean of the distinct-prime count also tends to zero. In both tail limits $m$ on the right of the probability condition may be replaced by any threshold between $m$ and $o(m^3/\log m)$.

Indeed $\varphi(k)\gg k^{9/10}$: for each sufficiently large prime $\ell$ use $(1-1/\ell)^{-1}\le\ell^{1/10}$ in the product for $k/\varphi(k)$, absorbing the remaining finite factors in an absolute constant. An eligible order therefore has totient greater than $m$ eventually. With $p>m+1$, none of these marks can be a root of a cyclotomic factor of a signed difference of width $m$. If two nonzero signed differences have only cyclotomic common factors, then every observed mark is accidental. Each costs at least $3\log m$ in the Sylvester bound, so there are at most $(m-1)/3$. This gives the same upper bound on tail probabilities as before.

For a fixed nontorsion source the discarded root weight is $O_F(m^{8/3})$, by the product of the norms of $\alpha^j-1$ through $j\le m^{4/3}$. The prime ideal theorem gives total root weight $(1+o_F(1))m^3$ in the dyad. There are at most $d$ marks per prime from this fixed source. Thus a native triple coincidence supplies $\gg_F m^3/\log m$ distinct eligible primes, proving the lower bounds for the stated threshold range.

Finally at most $O(m^{8/3})=o(p)$ multipliers per prime are excluded, by summing $\varphi(j)$ over the excluded orders. Each allowed mark still satisfies the geometric-progression mixing estimate on blocks of length $\lfloor p^{1/5}\rfloor=o(m)$. Its triple probability is $(1+o(1))p^{-2}$ uniformly. Summing the unweighted probabilities gives $(1+o(1))\sum_{m^3\le p<2m^3}1/p\sim(\log2)/(3\log m)$ by the prime number theorem. The expectation uses no independence between prime fields.

For an exact check take $m=12$, the degree-ten Salem polynomial $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, and the two differences $L,TL$. Read in increasing powers, the three binary words are $000111111000$, $110000001110$, and $011100000011$. Their common multipliers in $1728\le p<3456$ are exactly the scalar roots of $L$. Horner evaluation at every $1\le x<p$ gives $196$ such roots at $83$ distinct primes. Every one satisfies $`\mathop{\mathrm{ord}}_p(x)^3>12^4`$, so all are eligible.

## The size of a list above one prescribed residue

For a monic nontorsion unit $\alpha$ with degree $d$, let $S_m(\alpha)$ be its set of distinct ordinary endpoints. Take any finite packet of marked prime roots of its minimal polynomial, and write $w$ for its total log weight. For each residue vector $r$ let $N(r)$ count the distinct native endpoints giving $r$. Then

```math
 \max_r N(r)\le\left(1+2m\exp[((m-1)H-w)/d]\right)^d .
```

For any two distinct endpoints with the same readings, the absolute norm of their difference is at least $e^w$, by the determinant argument at all distinct marked roots. At embedding $\sigma$, all endpoints lie in the ball of radius $W_\sigma=m\max(1,|\sigma\alpha|)^{m-1}$. Scale each embedding by $W_\sigma$ and use the maximum norm in the real and complex coordinates. Different endpoints in this residue class are separated by at least $(e^w/\prod_\sigma W_\sigma)^{1/d}$, with conjugate complex embeddings counted twice in the product. Comparing the volumes of disjoint half-spacing balls to the enlarged unit ball gives the bound.

For any fixed Salem number $1<\beta<2$, with $H=\log\beta$, it follows that uniformly over all prime packets,

```math
 (mH-w)_+\le\log\max_r N(r)\le(mH-w)_+ +d\log(1+2m).
```

Indeed the real binary endpoints have adjacent gaps at most one and cover a range of length $\sum_{j<m}\beta^j$. Hence there are at least $\beta^m$ distinct endpoints. The number of residue vectors is at most $e^w$, giving the lower bound by pigeonholing, while an attained residue always has at least one endpoint. This counts the worst individual list after any specified collection of readings has been erased. [Gap argument and sharp sampling cost](the-optimal-three-word-exponent-in-prime-cycles-of-nearly-linear-size.md#the-number-of-linear-sized-primes-needed-for-one-fixed-source)

## Allowing incorrect readings at unknown positions

Take a packet of total weight $W$ for one unit and put $D=d\log m+(m-1)H$. Two distinct native width-$`m`$ endpoints can agree at marks of total weight at most $D$, by the upper bound on the norm of their difference. In an arbitrary received record permit a list $L_i$ of residues at mark $i$. Let $\Lambda=\sum_i(\log p_i)|L_i|$. If $A>D$ and $A^2>\Lambda D$, the number of distinct native endpoints agreeing with the permitted lists on weight at least $A$ is at most

```math
             J={\Lambda(A-D)\over A^2-\Lambda D}.
```

For each of the $s$ qualifying endpoints, assign fractions between zero and one to its matching coordinates to obtain exactly $A$ total weight. At coordinate $i$ and each symbol in $L_i$, add the fractions of all endpoints using that symbol. Weighted Cauchy–Schwarz bounds the sum of squared entries below by $(sA)^2/\Lambda$. The diagonal terms cost at most $sA$. Each pair of different endpoints shares coordinates of total weight at most $D$, so the off-diagonal terms cost at most $s(s-1)D$. Rearrangement gives the formula. This is the weighted Johnson argument.

For arbitrary independent channel errors applied separately to each word, suppose every possible output record has the displayed weight of agreement with its input, and every output uses lists with the same upper bound on $\Lambda$, yielding a common upper bound $J$ on list size. Then the three corrupted records coincide with probability at most $J^2\rho_m(\alpha)$. Write $\mu(z)$ for the native endpoint probabilities and $K(z,r)$ for the conditional output law given the native endpoint, using a common channel for all three draws. Each record sums mass from at most $J$ distinct native endpoints, so

```math
 \sum_r\left(\sum_z\mu(z)K(z,r)\right)^3
 \le J^2\sum_z\mu(z)^3\sum_r K(z,r)^3\le J^2\rho_m(\alpha).
```

A deterministic function of the native endpoint has collision probability at least the native one as well. Thus a bounded-list corruption rule preserves the full native exponential rate in that case. This handles input-dependent errors and lists at unknown coordinates. The uniform positive exponent before corruption, or for the unconditioned all-prime score above, remains open.
