# How many nonzero partition counts the retained score prefix forces

Fix $0<s\le\ln\tau$, where $\tau$ is the degree-ten Lehmer number. Retain the positive odd $m$ with $G_m\ge e^{sm}$, where $G_m$ minimizes $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial raises each root to its $`m`$th power with multiplicity. For this set $S$ put
~~~math
 P_S(x)=\prod_{m\in S}(1+x^m)^{24},\qquad
 Z_n(S)=[x^n]P_S(x)^n,\qquad
 C_s(X)=\#\{0\le n\lt X:13\nmid Z_n(S)\}.
~~~
The lower growth exponent of these actual coefficient counts satisfies
~~~math
             \liminf_{s\downarrow0}\ \liminf_{X\to\infty}
                   \frac{\ln C_s(X)}{\ln X}\ \ge\ \frac13.                 \tag{1}
~~~
For each $\epsilon>0$ and every sufficiently small **fixed positive** $s$, all sufficiently large $X$ satisfy $C_s(X)\ge X^{1/3-\epsilon}$. The same lower exponent holds for each prescribed nonzero residue modulo $13$. The sufficient exponent for a uniform gap is one at one fixed threshold, even as an upper limit in $X$. [Modular frequencies and first-drop alternative](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#why-one-zero-coefficient-matters)

## Concatenating blocks with known nonzero coefficients

On the full branch $C_s(X)/X\to169/183$, and each specified nonzero residue has density $169/2196$. Otherwise the first omitted odd size $M$ is finite. A polynomial with degree $d$ and log measure $H$ witnessing the omission satisfies $d\ln2+MH<sM$. At every $m\ge2M$ its log score is at most $2d\ln2+mH<sm$. Thus $S$ contains all odd sizes below $M$ and none at or above $2M$. In particular
~~~math
                6(M-1)^2\le D=\deg P_S=24\sum_{m\in S}m\le24M^2 .
~~~
All $Z_a(S)$ with $0\le a<M$ agree with their full values. Let $B$ be the set of those $a$ with nonzero residues, including zero since $Z_0=1$. The modular frequency theorem gives $|B|=(169/183+o(1))M$ as $M\to\infty$ and gives at least one representative of each nonzero residue in this prefix for all sufficiently large $M$. [Exact residue frequencies](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#exact-residue-frequencies-of-the-full-series-modulo-thirteen)

Let $Q$ be the least power of $13$ exceeding $(M-1)D$. For $0\le a<M$ and every $b\ge0$, Frobenius gives
~~~math
       Z_{a+Qb}(S)=[x^{a+Qb}]P_S(x)^a P_S(x^Q)^b
                    = Z_a(S)Z_b(S)\quad\text{in }\mathbb F_{13}.          \tag{2}
~~~
Indeed $a<Q$ and $\deg P_S^a<Q$. The only exponent of $P_S^a$ congruent to $a$ modulo $Q$ that can contribute is $a$. Consequently $C_s(Q^r)\ge |B|^r$ for every $r\ge1$, by choosing all $r$ base-$`Q`$ digits in $B$. For a prescribed nonzero residue and large $M$, choose the first $r-1$ digits in $B$ freely. Their product determines a permissible final digit giving the desired value. Comparison with neighboring powers of $Q$ gives lower exponent at least $\ln |B|/\ln Q=1/3+O(1/\ln M)$ in both cases. Every fixed prefix is retained at all sufficiently small $s$ since $G_m\ge2$. Hence on any finite branches approaching $s=0$, $M\to\infty$, proving (1).


## What the integer coefficients detect at powers of thirteen

Set $V_s(q)=q^{-1}P_S(-q)$. For $N=13^k+1$ with $k\ge1$ its coefficient $[q^{13^k}]V_s$ equals the nonnegative integer $[x^N]P_S$. For finite $S$ every integer from zero to $D$ occurs in $P_S$. Adding $24$ copies of a size $m$ to a complete interval $[0,B]$ gives the full interval $[0,B+24m]$ if $m\le B+1$. This holds successively for all odd $m<M$, starting with one. At that point $B=6(M-1)^2>2M$ for $M\ge3$, enough for every later size. The proof gives complete support on the full branch by using arbitrarily long prefixes.

Let $s_+(N)$ be the supremum of $s\in(0,\ln2]$ for which $[x^N]P_{S_s}>0$. Small $s$ retain a long enough prefix for this count to be positive. Put
~~~math
 F(v)=\left(\frac{\ln v}{\ln\ln v}\right)^3,\qquad
 \mathcal D=\liminf_{\deg P\to\infty} F(\deg P)\ln M(P).
~~~
Along $N=13^k+1$ one has the exact equality in the extended reals
~~~math
                       \liminf_{k\to\infty}F(N)s_+(N)=8\mathcal D.        \tag{3}
~~~
For each $0<c<18$ and every sufficiently large $k$, the integer Fourier coefficient at $13^k$ is positive throughout $0<s\le c/F(N)$. Exact agreement with the four nonzero residues modulo $13$ holds unconditionally for each $0<c<9/4$ in the same assertion. The larger range concerns integer positivity. [Full Euler coefficients](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#four-residues-for-the-original-euler-product-at-powers-of-thirteen) · [Louboutin's lower bound, Smyth, Section 4.2](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

Indeed, for $L\to\infty$ the prefix through $L$ survives at every $s\le c_1/F(L)$ with fixed $0<c_1<\mathcal D$. A witness to the contrary would have $d\ln2<sL$ and $H<s$. Its degree must tend to infinity since units of bounded degree and bounded measure have finitely many minimal polynomials and positive minimum log measure. Since $d<L$ eventually and $F$ is eventually increasing, this contradicts the definition of $\mathcal D$. Take $L$ to be the least odd integer at least $\sqrt{N/6}$. The prefix alone has total degree at least $N$ and fills the interval. Since $F(N)/F(L)\to8$, this proves the lower bound in (3). Taking $L=N$ instead proves the congruence range, since Louboutin's bound gives $\mathcal D\ge9/4$.

For the reverse bound suppose $\mathcal D<\infty$. Choose a sequence with $d\to\infty$ and $F(d)H\to\mathcal D$. Set $s=H+1/(\ln d)^4$. Every $`m>2d\ln2\,(\ln d)^4=:L_d`$ is omitted since that polynomial has log score at most $2d\ln2+mH$. The finite degree is at most $24(L_d+1)^2$. Choose the least $N=13^k+1$ above this bound. Then $\ln N=(2+o(1))\ln d$, $F(N)/F(d)\to8$ and the coefficient is zero. By monotonicity in the threshold, $s_+(N)\le s$. This proves (3). The same proof works for any unbounded increasing sequence of even indices with bounded successive ratios.

There is a concrete fixed-threshold consequence at $s=\ln\tau$. All odd sizes through $249$ are retained, so the integer coefficients at the first five powers of $13$, through $13^5=371293$, are positive. Indeed an omission through $249$ gives a unit below $\tau$, hence $d\ge56$ by the low-degree minima and the nonreciprocal bound. For $d\ge59$ one has $d\ln2>249\ln\tau$ since $\ln\tau<0.163$. For $56\le d\le58$, Voutier gives $H>\tfrac14(\ln\ln d/\ln d)^3>0.01$, whereas $249(0.163-0.01)<56\ln2$ also excludes this witness. The retained sizes $1,3,\ldots,249$ fill the integer interval through $24\cdot125^2=375000$. Through the first two powers the residues are also the exact modular ones by prefix agreement. [Low-degree comparison](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#why-one-zero-coefficient-matters) · [Voutier's explicit degree bound](https://arxiv.org/abs/1211.3110)

## A positive count certified by one interval of primes

The finite-group prefix theorem gives a certificate using ordinary subset sums in a specified prime interval even when their measured threshold exceeds the degree-only estimate. Fix $A,\gamma>0$ and $0<\eta<1/4$. Choose the height $W$ so $K=\lceil(1+\gamma)W\ln W\rceil$ is the least odd integer above $\sqrt{N/6}$. Take the least $n\ge K$ with
~~~math
 n/K\ge\tfrac12\log_2\!\left(2\pi e\,n(1+\sqrt{A\ln n/2})^2\right)
~~~
and put $Y=2^{n-1}$. At each prime $Y<p<2Y$, minimize $\ln B(x)/n$ over multipliers of order above $p^{1/2-\eta}$, where $B(x)$ is the least number of residues containing $1-n^{-A}$ of the fair sums of subsets of the first $n$ powers. Cap the $`\lfloor Y^{1-\eta}\rfloor`$th smallest prime value at the fixed positive $s_0(\eta)$ of the prefix theorem. At this measured threshold every odd size through $K$ is retained. Consequently $[x^N]P_S>0$. This uses width
~~~math
                         n\sim\frac{\sqrt N\ln N}{4\sqrt6\,\ln2}.
~~~
This implication holds at each sufficiently large $N$. Uniform positivity of the measured thresholds remains open. [Prefix bound from one prime interval](the-modular-duplication-ratio-from-ordinary-subset-sums-carrying-almost-all-the-words.md#a-lower-bound-at-a-threshold-read-from-one-prime-interval)

## Relative size of the positive Euler coefficients

In the larger range $0<s\le c/F(N)$ with any fixed $0<c<8\mathcal D$, the integer coefficient is actually asymptotic to the full one. There is $\beta>0$ depending on $c$ with
~~~math
  1-\frac{[x^N]P_S}{[x^N]P_{S_0}}\ll_c e^{-N^\beta},\qquad
     [x^N]P_{S_0}\sim\frac{e^{2\pi\sqrt N}}{2N^{3/4}} .
~~~
Indeed choose $\gamma>0$ with $c(1/2+\gamma)^3<\mathcal D$. The same degree bound as above retains all odd $m\le L=\lfloor N^{1/2+\gamma}\rfloor$, since $F(L)/F(N)\to(1/2+\gamma)^3$.

For completeness take $u=\pi/\sqrt N$. Independently choose each of the $24$ copies of odd size $m$ with probability $1/(e^{um}+1)$ and let $Y$ be their total size. Conditioning on $Y=N$ makes all full choices of size $N$ equiprobable. The probability of choosing any copy above $L$ before conditioning is $O(u^{-1}e^{-uL})$ by summing a geometric series. We show $\Pr(Y=N)\sim u^{3/2}/(2\pi^{3/2})$, so conditioning preserves the asserted exponential tail after taking any $0<\beta<\gamma$.

Riemann summation gives $\mathbb E Y=\pi^2/u^2+O(1/u)$ and $`\sigma^2=\mathop{\mathrm{Var}}Y\sim2\pi^2/u^3`$. The integrals are $`\int_0^\infty t/(e^t+1)\,dt=\pi^2/12`$ by the alternating series, and $`\int_0^\infty t^2 e^t/(e^t+1)^2\,dt=\pi^2/6`$ by integration by parts. The factor $12$ is from the odd lattice and the copies. The third absolute moments of the individual centered summands sum to $O(u^{-4})=o(\sigma^3)$ by exponential decay. The rescaled centered characteristic function thus tends to $e^{-v^2/2}$ at each fixed frequency $v$, by Taylor expansion.

On $[-\pi,\pi]$ the absolute characteristic function is at most $\exp(-c_0\sum_{j=1}^J\sin^2((2j-1)\theta/2))$ for an absolute $c_0>0$, using $J=\lfloor1/(2u)\rfloor$ and the individual Bernoulli factors. For $|\theta|\le1/J$ the sum is $\gg J^3\theta^2$ by the elementary sine bound. For $1/J\le|\theta|\le\pi-1/J$ it is at least $J/2-1/(4|\sin\theta|)\gg J$ from the finite cosine sum. For $\pi-1/J<|\theta|\le\pi$ the first half of the terms are bounded below individually by a positive constant since their sines become cosines at $\pi-|\theta|$. Fourier inversion therefore gives $\Pr(Y=N)\sim1/(\sqrt{2\pi}\sigma)$ by dominated convergence near zero and exponential decay elsewhere, as $N-\mathbb E Y=o(\sigma)$.

Finally midpoint summation on the odd lattice gives $\ln P_{S_0}(e^{-u})=\pi^2/u+O(u)$ by integrating $\ln(1+e^{-t})$, whose second derivative is integrable. Since $[x^N]P_{S_0}=\Pr(Y=N)e^{uN}P_{S_0}(e^{-u})$, this proves the coefficient asymptotic. It gives closeness in relative size throughout the stated threshold range, including cases where the exact residue modulo $13$ is unknown.

## A lower exponent from a critical point modulo thirteen

Suppose the selector is finite. Work over the algebraic closure of $\mathbb F_{13}$. Put $P=P_S\bmod13$ and $B(x)=P(x)/x$. Suppose $a\ne0$, $B(a)\ne0$ and the zero of $B(x)-B(a)$ at $a$ has order $e$ for some divisor $e\ge2$ of $12$. Then
~~~math
        C_s(X)\ \ge
        \ \left(\frac{X}{13D}\right)^{\log_{13}(13-12/e)}
                       \qquad(X\ge D).                                \tag{4}
~~~
In particular a simple critical point away from the zeros and poles gives exponent $\log_{13}7$. For example $a=1$ supplies this bound if $\sum_{m\in S}m=-1$ and $\sum_{m\in S}m^2\ne0$ in the field. Indeed $xB'/B=24\sum_m m x^m/(1+x^m)-1$ has value $12\sum_m m-1$ and derivative $6\sum_m m^2$ there.

Use the section states $F_S(z)H(x(z))$ from the finite-selector proof, where $z=x/P(x)$, the polynomial $H$ has degree less than $D$, and a digit $i$ sends it to $H_i=\Lambda_i(HP^i)$. At $a$ one has
~~~math
      H_i(a)^{13}=[t^{12}](a+t)^{12}H(a+t) B(a+t)^i .
~~~
To verify it, use $HP^i=\sum_{j=0}^{12}x^j(\Lambda_j(HP^i))^{13}$, substitute $x=a+t$, and multiply by $(a+t)^{12-i}$. For extraction at degree $12$ the thirteenth powers are constants, and $\binom{12-i+j}{12}$ vanishes in the field unless $j=i$.

If $H(a)\ne0$, divide the displayed reading by $B(a)^i$. It is the value at $i$ of a polynomial in the digit of degree exactly $b=12/e$. Indeed write $B(a+t)/B(a)=1+ct^e+\cdots$ with $c\ne0$ and expand by binomial coefficients. The highest coefficient is $a^{12}H(a)c^b/b!$, nonzero in the field. At least $13-b$ of the children therefore still have nonzero reading at $a$. Starting from $H=1$ and reading $r$ digits gives at least $(13-b)^r$ such strings. For any resulting polynomial the first nonzero term of $F_S(z)H(x(z))$ has index below $D$, since $x(z)=z+O(z^2)$ and $F_S(0)=1$. Each string therefore yields a distinct nonzero coefficient below $D13^r$. Choosing the largest $r$ with $D13^r\le X$ proves (4). This improves (1) under the indicated ramification condition. Whether the condition holds for every possible first omission is open. [Finite-selector coefficient states](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#how-far-one-must-go-in-each-residue-class)

The same point yields a bound whenever $e\ge2$ is coprime to $13$. Take $r$ to be the multiplicative order of $13$ modulo $e$, put $q=13^r$ and write $b=(q-1)/e=\sum_{\ell=0}^{r-1}b_\ell13^\ell$. Then, for every $X\ge D$,
~~~math
             C_s(X)\ge
             \left(\frac{X}{qD}\right)^{
                      \log_q\left(\prod_{\ell=0}^{r-1}(13-b_\ell)\right)} . \tag{5}
~~~
For $0\le i<q$, let $\Lambda_{q,i}$ retain the coefficients at indices $qn+i$ and reindex them by $n$. The $r$-digit section sends $H$ to $H_i=\Lambda_{q,i}(HP^i)$, by the same coefficient identity as for one digit, using $P(x)^{qn}=P(x^q)^n$. The polynomial states have coefficients in $\mathbb F_{13}$ and degree less than $D$. Thus $HP^i=\sum_{j<q}x^j(\Lambda_{q,j}(HP^i))^q$. At $x=a+t$, the $`q`$th powers are constant modulo $t^q$. Multiplying by $(a+t)^{q-1-i}$ and extracting degree $q-1$ isolates the term $j=i$. Indeed $\binom{q-1-i+j}{q-1}$ is zero in characteristic thirteen when $j\ne i$, by the base-$`13`$ binomial formula. This gives
~~~math
        H_i(a)^q/B(a)^i
           =[t^{q-1}](a+t)^{q-1}H(a+t)
                             \bigl(B(a+t)/B(a)\bigr)^i
           =\sum_{j=0}^{b} c_j\binom ij .
~~~
With $B(a+t)/B(a)=1+ct^e+O(t^{e+1})$ one has $c_b=a^{q-1}H(a)c^b\ne0$ when $H(a)\ne0$.

Write $i=\sum i_\ell13^\ell$ and $j=\sum j_\ell13^\ell$. Comparing coefficients in $(1+y)^i=\prod_\ell(1+y^{13^\ell})^{i_\ell}$ gives $\binom ij=\prod_\ell\binom{i_\ell}{j_\ell}$ in the field. Regard each factor on the right as a polynomial of degree $j_\ell\le12$ in the digit $i_\ell$. In lexicographic order starting with the most significant digit, the leading monomial in the reading has exponents $(b_{r-1},\ldots,b_0)$, since every $j<b$ has a smaller digit at the first position where it differs from $b$, and $c_b\prod_\ell (b_\ell!)^{-1}\ne0$. Such a polynomial is nonzero at at least $\prod_\ell(13-b_\ell)$ points of the digit grid. Induct on the number of digits. The leading coefficient in the most significant variable has the remaining leading exponents. For each assignment of the lower digits where that coefficient is nonzero, at least $13-b_{r-1}$ choices of the highest digit preserve nonvanishing. Iterating these $q$-sections and completing each nonzero state at some index below $D$ proves (5).

## An explicit one-fifth exponent at the degree-ten benchmark

For every fixed $0<s\le\ln\tau$ and each $b\in\mathbb F_{13}^\times$, the number of indices below $X$ with $Z_n(S_s)\equiv b\bmod13$ is $\gg_s X^{1/5}$ for all sufficiently large $X$. This gives a numerical exponent at the sharp threshold in addition to the limiting one-third bound at smaller thresholds.

On the finite branch we have $M\ge251$ by the prefix proof above. Put $13^r\le M<13^{r+1}$, so $r\ge2$. We construct an alphabet of nonzero indices $a<M$ with $|B|\ge Q^{1/5}$ and $aD<Q$, using a power $Q$ of $13$. Equation (2) then multiplies the coefficient residues along strings in this alphabet. On the full branch the natural frequencies already give the assertion.

If $r=2$, take $Q=13^{10}$. All $0\le a<195$ satisfy $aD<Q$ since $D\le24M^2<24\cdot13^6$. There are $177>13^2$ nonzero full coefficients in that interval. For a reproducible fixed-field check, their counts in the successive fifteen blocks of length thirteen are
~~~math
           13,13,10,11,13,11,12,13,9,10,13,13,13,12,11 .
~~~
Each entry for block $j$ is obtained by taking the thirteen initial digit states $\Lambda_i(AE)$ and applying the base-$`13`$ digits of $j$ in reading order, then counting nonzero constant coordinates. Here $A=1-9z+9z^2-z^3$, $E=A^{10}(1+z)^6$ and each digit $v$ acts by $J\mapsto\Lambda_v(JE)$. All $195$ coefficients equal the arithmetic ones because their indices are below $M$. [The modular digit identities](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#positive-lower-density-at-the-single-prime-thirteen)

For $r\ge3$ take $Q=13^{3r+4}$ and $0\le a<13^r$. Again $aD<Q$. After $r-1$ digits the full state is either the initial $A$ or a nonzero vector in dimension three. At least six choices of the final digit give a nonzero output in either case. For $A$ all thirteen outputs are nonzero. For a vector the output at digit $i$ is its scalar product with the row $(d_i,d_{i-1},d_{i-2})$, where $d_j=[z^j]E$. In each of the three successive groups of four rows starting at $0,4,8$, any three span the whole space. In lexicographic order the four determinants for each group are respectively $(1,7,11,3)$, $(1,3,6,9)$ and $(3,10,4,8)$ modulo thirteen. Thus each group gives at least two nonzero readings. We have at least $6\cdot13^{r-1}$ good digits, whose fifth power exceeds $13^{3r+4}$ for $r\ge3$.

In both cases $0,1$ are among the chosen block values and $Z_0=1$, $Z_1=11\bmod13$. Since $11$ has order twelve, after any string of $\ell$ blocks, eleven further blocks chosen from $0,1$ can arrange any desired nonzero residue. Distinct initial strings give distinct indices below $Q^{\ell+11}$. Taking the largest such $\ell$ with $Q^{\ell+11}\le X$ proves the uniform exponent for each residue.
