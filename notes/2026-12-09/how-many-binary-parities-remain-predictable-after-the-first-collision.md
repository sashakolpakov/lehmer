# How many binary parities remain predictable after the first collision?

Let $p$ be odd, $y\in\mathbb F_p^\times$, $W$ a uniform $n$-bit word, $S(W)=\sum_{i<n}W_i y^i$, and $h_n=H(S(W))$ in natural units. For a mask $a\in\mathbb F_2^n$ write
$$
 \beta(a)=\mathbb E\left|\mathbb E[(-1)^{a\cdot W}\mid S(W)]\right|.
$$
This is twice the maximum probability of predicting the parity from the prime endpoint, minus one. It is computable by taking the difference of the two parity counts in each endpoint fiber, summing absolute values, and dividing by $2^n$. Write $r_\rho(n)$ for the dimension of the span of all masks with $\beta(a)\ge\rho$, for $0<\rho\le1$.

For any $1\le b\le n$, $J=\lfloor n/b\rfloor$ and integer $0\le t\le J$,
$$
 h_n\ \ge\ (1-2^{-t})h_b
     +\tfrac12(1-t/J)r_\rho(n)\,j(\rho^2),\qquad
 j(z)=\tfrac12[(1+z)\ln(1+z)+(1-z)\ln(1-z)] .                 \tag{1}
$$
One may replace $r_\rho(n)j(\rho^2)$ by $\int_0^1 r_v(n)\,d[j(v^2)]$. For the last injective prefix $h_b=b\ln 2$. The second term applies even to weak predictors with advantage strictly below $1/4$. For example if $J\to\infty$, $r=r_\rho(n)>0$ and $\ln(2+b/r)=o(J)$, one can take $t=o(J)$ with $b2^{-t}=o(r)$, giving $h_n\ge h_b+[j(\rho^2)/2-o(1)]r$ for fixed $\rho$. Every lower bound for $h_n$ also bounds $\ln|S_n(y)|$.

## Two readings of one word

For any prescribed set of complemented sites $I$, the endpoints $S(W)$ and $S(W\oplus1_I)$ have the same marginal. From the pair one recovers the sums on $I$ and $I^c$ using addition and subtraction and the inverse of two in the prime field. Conversely those two sums determine the pair. Thus
$$
 I(S(W);S(W\oplus1_I))=2h_n-h_I-h_{I^c}.                       \tag{2}
$$
Here $h_I$ is the ordinary fair sum entropy on $I$. In particular two consecutive blocks of lengths $b,c$ give the exact difference $2h_{b+c}-h_b-h_c$ as mutual information.

Every parity of bias one is determined by both readings, up to a known sign. The exact parity rank $r_1(n)$ is the codimension of the span of $w\oplus w'$ over all pairs with equal prime endpoints. Any independent list of such masks gives independent fair parities, so data processing in (2) gives
$$
 h_{2b}\ge h_b+\tfrac12 r_1(2b)\ln2,\qquad
 h_{2^k b}\ge h_b+\tfrac12\ln2\sum_{i=1}^k r_1(2^i b).          \tag{3}
$$
At the first collision width $b+1$, fix a signed relation of degree $b$. Every fitting shift is also a relation. The resulting parity masks are translates of a polynomial with end coefficients one modulo two, hence $m-b$ shifts are independent at width $m\ge b+1$. Therefore $r_1(m)\le b$. For $b=o(n)$ even the maximal contribution in (3) is $O(b\ln(en/b))=o(n)$. An approximate parity can persist despite signed collisions that destroy exact factorization.

For any rank-$s$ parity reading $Z=L W$, the data-processing bound in (2) also gives $I(S;S')\ge s\ln2-2H(Z\mid S)$. Indeed $H(Z\mid S')=H(Z\mid S)$ after translating the syndrome by $L1_I$, and $I(S;S')\ge H(Z)-H(Z\mid S)-H(Z\mid S')$. This deterministic inequality and (1) use different error measurements.

## Allowing weak predictors while preserving a complete block

Choose $t$ disjoint blocks among the first $J$ consecutive blocks of length $b$. Let $V\subset\mathbb F_2^n$ consist of masks constant on every chosen block, arbitrary elsewhere. Take $U$ uniform on $V$, independent of $W$, and put $W'=W\oplus U$. Conditional on the coset of $W$ modulo $V$, the two words are independent uniform points in that coset. Let $f_a$ be an optimal parity sign decoder. Thus $f_a$ has values $\pm1$ and $\mathbb E[(-1)^{a\cdot W} f_a(S(W))]=\beta(a)$. Conditional independence and Jensen give
$$
 \mathbb E[(-1)^{a\cdot U} f_a(S(W)) f_a(S(W'))]\ge\beta(a)^2.
$$
Whenever $a$ is nonzero on $V$, its parity on $U$ is fair. The two decoders together provide at least $j(\beta(a)^2)$ information about that parity from $S(W),S(W')$, by the binary prediction error bound. Independent parities on $V$ have additive lower bounds on their information, by conditional entropy subadditivity.

The two individual endpoints are each independent of $U$. The chain rule and (2) therefore give
$$
 2h_n-\mathbb E(h_{\operatorname{supp}U}+h_{(\operatorname{supp}U)^c})
 = I(S;S'\mid U) = I(S;S')+I(U;S,S').
$$
Here $h_{(\operatorname{supp}U)^c}$ denotes the entropy on the complementary sites. Either side includes an entire chosen block with probability at least $1-2^{-t}$, hence each expected partial entropy is at least $(1-2^{-t})h_b$ by independence of disjoint sites.

Finally, choose $r=r_\rho(n)$ independent masks of bias at least $\rho$ and $r$ pivot sites giving an invertible minor of their matrix. Choose the $t$ protected blocks uniformly. Each pivot is in their union with probability at most $t/J$. All pivot sites outside the chosen blocks are free coordinates for $U$ and their columns remain independent. At least $r(1-t/J)$ rows on average can therefore be selected with independent restrictions to $V$. This proves (1). For the integrated version, at any fixed $V$ the maximum total weight of independent restricted masks, with weight $j(\beta(a)^2)$, equals the integral of the ranks of all the superlevel sets, by choosing a basis greedily in decreasing weight order. The pivot argument at each threshold and linearity of expectation prove the result. No one choice of protected blocks has to maximize every individual threshold.

## Exact rank two and weak rank equal to the entire width

Let $\phi=(1+\sqrt5)/2$. At all sufficiently large reducing primes of $T^2-T-1$ and $n=\lfloor\log_2 p\rfloor$, the native and prime binary partitions agree. Indeed any nonzero evaluation of a signed word has absolute norm $O(\phi^n)<p$, so cannot reduce to zero. Every native collision is a multiple of $T^2-T-1$. Conversely the $n-2$ shifts of this signed relation all occur, proving $r_1(n)=2$ when $n\ge2$.

In contrast, $r_{1/4}(n)=n$ at these same primes. Every individual digit can be predicted with probability at least $5/8$ from the complete prime endpoint. An explicit lower bound for the bias is
$$
 c_\phi=\sin(\pi/\sqrt5)\prod_{k\ge1}
                     \cos^2(\pi\phi^{-k}/\sqrt5)>1/4 .
$$
Use as a complex test of modulus one $\exp(2\pi i\,\phi^{-i} S(W;\phi)/\sqrt5)$, a function of the prime endpoint by faithfulness. Its correlation with $(-1)^{W_i}$ has modulus $\sin(\pi/\sqrt5)$ times the product of $|\cos(\pi\phi^j/\sqrt5)|$ over $-i\le j<n-i$, $j\ne0$. For every $j>0$, the difference $(\phi^j-(-1/\phi)^j)/\sqrt5$ is an integer by the Fibonacci recurrence. Thus the two-sided product of the absolute cosines equals the squared one-sided product displayed above. The finite product is larger. Its modulus bounds the optimal sign bias below by conditioning on the prime endpoint. This is the Pisot Fourier-product argument with one digit's cosine changed to a sine. [Peres, Schlag and Solomyak, Sixty years of Bernoulli convolutions](https://gauss.math.yale.edu/~ws442/papers/sixty.pdf)

For a rational check put $P_0=22/7$, $f=1618/1000$, $u=2237/1000$, $v=2236/1000$. Thus $f<\phi$ and $v<\sqrt5<u$. Write $x_k=P_0/(vf^k)$. Lower-bound the sine by $1-P_0^2(1/2-1/u)^2/2$, each cosine at $1\le k\le7$ by $1-x_k^2/2+x_k^4/24-x_k^6/720$, and the remaining squared-cosine product by $1-(P_0/v)^2 f^{-16}/(1-f^{-2})$. The product of the sine bound, the seven squared bounds and the tail bound exceeds $2535/10000$ by rational arithmetic. The tail estimate follows from $\cos^2x\ge1-x^2$ and multiplication of numbers in $[0,1]$.

There are splitting primes of positive density at which either root has order greater than $p^{1/3}$. Apart from the ramified prime, the splitting primes are $p\equiv\pm1\pmod5$. For $X<p\le2X$ those with a root of order at most $(2X)^{1/3}$ divide the product of $|N(\phi^j-1)|$ up to that index. Its logarithm is $O(X^{2/3})$, so the excluded number of primes is $O(X^{2/3}/\ln X)$. This example establishes the distinction at the original width under the order cutoff. The lower bound on the weak parity ranks needed for general eligible multipliers remains open.

Exact endpoint-fiber enumeration checked the parity-rank condition in (3) at balanced splits and the gains in (1) for 3,928 triples covering all primes $5\le p<80$, all nonzero multipliers, and $2\le n\le \min(7,\lfloor\log_2 p\rfloor+1)$. In each triple all parity masks were enumerated. Thresholds $0.3,0.5,1$ and block lengths one and $\lfloor n/2\rfloor$ were checked at every admissible $t$. Entropies in the finite check used floating point; the inequalities above follow from the proofs.

## Which units admit a single Fourier character detecting a deep digit?

Let $P$ be the irreducible minimal polynomial of an algebraic unit $\alpha$ that is not a root of unity. At an interior site $i$, write $D=\min(i,n-1-i)$. For an additive character $\chi$ of $\mathbb Z[\alpha]$ use the test $\chi(S_n(\alpha))$, and take the absolute correlation with $(-1)^{W_i}$. The supremum is over the entire character torus and may vary with the site and width.

* If $P$ has no unit-circle root, an absolute correlation $c_P>0$ is attainable at every width and site.
* If $P$ has a unit-circle root, that supremum tends to zero as $D\to\infty$. In fact it is at most $C_P\exp(-c_P\log^*(2+D))$, where $\log^*$ counts iterated natural logarithms to reach two. This upper bound applies to every single additive character of every prime reduction, since a prime character pulls back to the order. Nonlinear prediction of the bit is a different question.

The qualitative obstruction is the triviality of the homoclinic group of an irreducible nonhyperbolic toral automorphism. A related $\log^*$ Fourier decay estimate for the one-sided Salem Bernoulli convolution is due to Marshall-Maldonado and Solomyak. The finite-window estimate here allows a varying character anywhere in the power order’s dual torus and one or more distinguished sine factors. [Lind and Schmidt, Examples 3.3 and 3.4, homoclinic points](https://sites.math.washington.edu/~lind/Papers/HomoclinicPoints.pdf) · [Marshall-Maldonado and Solomyak, Appendix](https://arxiv.org/abs/2601.15035)

To see the qualitative obstruction, define centered phases $x_j\in[-1/2,1/2)$ by $\chi(\alpha^{i+j})=e^{2\pi i x_j}$. At the central site the correlation is $|\sin(\pi x_0)|\prod_{j\ne0}|\cos(\pi x_j)|$ over the available interval. The phases obey $q=P(S)x\in\mathbb Z^{\mathbb Z}$ for the forward shift $S$. If a fixed correlation $\delta>0$ persisted, these characters, recentered using multiplication by the unit $\alpha^i$, would have a subsequential limit on the compact character torus. The limiting character still has the product bound on every fixed symmetric window, since the absolute factors are continuous on the circle and at most one. Its centered phase sequence is square summable because $|\cos(\pi v)|\le e^{-2v^2}$ on $[-1/2,1/2]$. Thus $q$ is an integer sequence of finite support. In Fourier series its Laurent polynomial $Q(z)=\sum_j q_j z^j$ satisfies $Q(z)=P(z^{-1})\widehat x(z)$. Square integrability forces $Q(\lambda^{-1})=0$ at a unit root $\lambda$ of $P$. Irreducibility, monicity and the unit constant term give $Q/P(z^{-1})\in\mathbb Z[z,z^{-1}]$. This makes every $x_j$ an integer, contradicting the central sine bound.

For the converse, the Laurent series of $1/P(z^{-1})$ on an annulus about the circle has real coefficients $a_j$ decaying exponentially in both directions and $P(S)a=1_{j=0}$. Partial fractions show there is a fixed positive integer $B$ such that every $B a_j$ is an algebraic integer: each coefficient is an integral combination of terms $\lambda^t/P'(\lambda)$ over a subset of roots, up to possible integral polynomial terms. One may choose $B$ clearing the finitely many denominators $P'(\lambda)$ in the splitting field, since all roots are units. At least one $Ba_j$ is nonintegral, or else the exponentially decaying sequence would have finite integral support and its Laurent polynomial times $P(z^{-1})$ would equal the nonzero constant $B$. Every rational coordinate $Ba_j$ is an integer. Thus no cosine vanishes; shift any nonintegral coordinate to the central sine position. The residues $Ba_j$ modulo one form a homogeneous $P$-recurrence, so the first $d=\deg P$ coordinates define a character on the power basis of $\mathbb Z[\alpha]$ with all these phases. Absolute summability of the squared small tails makes its two-sided product positive. Shifting the character by the inverse unit power places the center at any specified site.

### An effective bound on finite phase sequences

Suppose one unit-circle conjugate $\lambda$ exists and a symmetric window $[-D,D]$ gives correlation at least $0<\delta\le1$. The centered representatives obey
$$
 \sum_{|j|\le D}x_j^2\le E=1+\ln(1/\delta),\qquad
 \operatorname{dist}(x_0,\mathbb Z)\ge\delta/\pi.
$$
On $[-D,D-d]$ the integers $q_j=P(S)x_j$ have at most $K=\lfloor\|P\|_1^2 E\rfloor$ nonzero entries, by convolution's Euclidean norm bound. Each $|q_j|\le\|P\|_1$.

Fix $R\ge2d$. Suppose all carries in $R<|j|\le R+G$ vanish, within $[-D,D-d]$. For $G\ge 8d$, choose an index $a$ deep in the left gap and an index $b$ deep in the right gap such that $d$ consecutive representatives starting at each index have maximum modulus at most $C_d\sqrt{E/G}$. One can use disjoint $d$-site blocks in the outer half of each gap. With $Q(z)=\sum_{|j|\le R}q_j z^j$, sum the recurrence for $a\le j<b$ with weights $\lambda^{-j}$. Interior terms vanish by $P(\lambda)=0$. The remaining terms only use the selected edge blocks, giving $|Q(\lambda^{-1})|\le C_P\sqrt{E/G}$.

If $Q(\lambda^{-1})\ne0$, its absolute value is at least
$$
 [(2R+1)\|P\|_1]^{-(d-1)} M(P)^{-2R}
$$
by the integral norm of $z^R Q(z)$ at $\lambda^{-1}$ and the unit property. Thus for $G\ge C_P E\delta^{-2}\exp(C_P(R+1))$ the value must vanish. In that case $Q=P(z^{-1})Z$ with $Z$ an integral Laurent polynomial. The coefficient sequence $z_j$ is supported in $[-R+d,R]$ (take $Z=0$ when $Q=0$). On $[a,b+d-1]$, the difference $v=x-z$ is a homogeneous $P$-recurrence. Write $v_j=\sum_u A_u\lambda_u^j$ using the distinct roots of $P$. Inverting the fixed Vandermonde matrix on each of the two selected edge blocks gives $|A_u\lambda_u^a|,|A_u\lambda_u^b|\le C_P\sqrt{E/G}$. Here $z=0$ on those blocks. Since $a<0<b$, one of the two modulus multipliers is at least one for every root. Consequently $|x_0-z_0|\le C_P\sqrt{E/G}<\delta/\pi$ on increasing the constant, a contradiction.

Start at $R_0=2d$ and recursively take $R_{j+1}=R_j+\lceil C_P E\delta^{-2}\exp(C_P(R_j+1))\rceil$. If $D\ge d+R_{K+1}$, one of the $K+1$ disjoint annuli has no nonzero carry and gives the contradiction just proved. This is an explicit recursive bound once the indicated constants for $P$ are fixed. To invert its order of magnitude, set $v_j=C'_P(R_j+E+1)$ with sufficiently large $C'_P$. Since $\ln(1/\delta)\le E$, one has $v_{j+1}\le \exp(2v_j)\le \exp(\exp(v_j))$. Thus $\log^* D\le O_P(1)+2(K+1)+\log^*v_0\ll_P E$. Rearranging gives the claimed finite-window decay.

More generally, take any parity mask with a selected site at depth $D$, and let $w$ be the number of selected sites within the symmetric window of radius $D$ about this site. Each selected cosine becomes a sine. Charging $1/4$ to the squared phase at each such site gives $E=1+w+\ln(1/\delta)$ in the same proof. Consequently the absolute correlation of this parity with any one character is at most
$$
 \min\{1,\exp(C_P(1+w)-c_P\log^*(2+D))\}.
$$
This gives a lower bound on the Fourier complexity of a nonlinear sign decoder in the prime field. With normalized Fourier coefficients, a decoder of bias $\beta$ requires their absolute sum to be at least $\beta$ divided by the displayed bound. If the decoder uses $k$ frequencies and has modulus at most one, Parseval and Cauchy–Schwarz bound that absolute sum by $\sqrt k$. In particular every bounded-frequency decoder has vanishing bias on a bounded-weight parity that uses a site moving arbitrarily deep into the word at a fixed Salem source.
