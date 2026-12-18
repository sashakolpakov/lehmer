# How a first omitted width forces growing powers of thirteen

Fix $0<s\le\ln\tau$, where $\tau$ is the degree-ten benchmark. Let $S$ be the positive odd sizes whose minimum root-power score is at least $e^{sm}$. Write
~~~math
 P_S(x)=\prod_{m\in S}(1+x^m)^{24},\qquad
 Z_n(S)=[x^n]P_S(x)^n,\qquad V_n(S)=v_{13}(Z_n(S)).
~~~
Here $v_{13}$ is the exponent of $13$ in a positive integer. The size one is always retained, so these integers are positive. The known alternative is that $S$ is full if the infimum $h$ of log Mahler measures of nontorsion units satisfies $h\ge s$. Otherwise $S$ is finite. In the latter case, if $M$ is its first omitted size, $D=\deg P_S\le24M^2$ and $Z_{30}(S)=0\bmod13$. All sizes through $30$ survive throughout this range of $s$. [Score bounds and the common coefficient at thirty](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#why-one-zero-coefficient-matters)

We give an explicit sequence $N_r$, independent of $s$, for which
~~~math
 \begin{array}{ll}
 h\ge s: & Z_{N_r}(S)\equiv11\pmod {13}\quad(r\ge1),
 \\ h\lt s: & V_{N_r}(S)\ge42r\quad\text{for all sufficiently large }r .
 \end{array}                                                        \tag{1}
~~~
Thus $\liminf_r V_{N_r}(S)/r<42$ at any one positive threshold in this range would establish a uniform gap. Coefficients divisible by growing powers of thirteen are admissible in this test. For every fixed $0<s\le56\ln2/390$ a first omission gives equality $V_{N_r}(S)=42r$ for all sufficiently large $r$, as proved below. The [four-coefficient theorem](#four-coefficients-with-exact-total-valuation-at-the-benchmark) gives exact valuation across the entire benchmark range. Proving that the arithmetic counts take the valuation-zero branch at one fixed positive threshold remains open.

## One factor for each occurrence

Put $p=13$. Suppose $S$ is finite and choose a positive integer $a$ with $p^a\ge D$. In the digits of $n$ read from least significant to most significant, select disjoint occurrences of
~~~math
                       0^a\,4\,2\,0^a .                                \tag{2}
~~~
An exponent on zero denotes repetition. Leading zeros are allowed. If there are $t$ chosen occurrences, then $V_n(S)\ge t$.

Here is an integral proof. Set $B(x)=P_S(x)/x$. Its exponents lie in $[-1,D-1]$, and $Z_n(S)$ is the constant term of $B^n$. For a Laurent polynomial $A$ over the integers put $R_0(A)=A$ and
~~~math
        R_j(A)=A(x)^{p^j}-A(x^p)^{p^{j-1}}\qquad(j\ge1).
~~~
All its coefficients are divisible by $p^j$, since $A(x)^p\equiv A(x^p)\bmod p$ and raising two polynomials equal modulo $p^b$ to the $`p`$th power preserves equality modulo $p^{b+1}$ when $b\ge1$. Telescoping gives $A(x)^{p^i}=\sum_{j=0}^i R_j(A)(x^{p^{i-j}})$. We use only this ghost-term identity and its coefficient divisibility. [Mellit and Vlasenko, Section 2](https://arxiv.org/abs/1306.5811)

Write $n=\sum_i d_i p^i$ and apply the identity to each $A=B^{d_i}$. A term chooses a $j_i\in[0,i]$ for each digit and has a factor $p^K$, where $K=\sum_i j_i$. Terms with $j_i>0$ at a zero digit vanish. Mark the digit interval $[i-j_i,i]$ for each $j_i>0$. At most $K$ chosen occurrences in (2) meet any marked interval. Indeed, every occurrence that meets $[i-j_i,i]$ also meets $[i-j_i,i-1]$, because the only alternative is an occurrence starting at $i$, and its first digit would be zero. Disjoint occurrences occupy distinct positions in this latter interval of length $j_i$.

Divide out $p^K$ coefficientwise in the individual factors. Every boundary immediately before or after an untouched occurrence is a cut across which no marked interval extends. At a cut at position $l$, exponents contributed by subsequent factors are multiples of $p^l$. The exponent contributed by earlier factors lies between $-(p^l-1)$ and $(D-1)(p^l-1)$. This follows from the support of $B^{d_i p^i}$, which also bounds the support of each telescoping term at $i$. For a contribution to the constant term, the earlier exponent must therefore equal $up^l$ for some carry $0\le u\le D-1$.

Between cuts the coefficients can be multiplied as ordinary integer matrices indexed by these carries. For a segment of $b$ digits starting at $l$, write its product after division by the chosen powers of $p$ as $C(x^{p^l})$. The entry from $u$ to $v$ is $[x^{p^b v-u}]C(x)$. The initial and final carries are zero, and matrix multiplication sums all compatible choices at the intermediate cuts. Subdividing an untouched occurrence digit by digit uses $C=B^d$ at digit $d$. A run of $a$ zeros allows only $u=p^a v$, hence gives the projection onto carry zero. The two projections in (2) enclose the scalar
~~~math
                 [x^0]B(x)^4 B(x^p)^2\equiv Z_{30}(S)=0\pmod p .
~~~
Here $4+2p=30$. Thus every untouched occurrence supplies a further factor of $p$, even after the earlier divisions. Each term has valuation at least $K+\max(0,t-K)\ge t$. Summing proves the claim.

## One prescribed sequence of indices

Start with the low digit $1$. Append, in reading order, $42r$ copies of the word
~~~math
                        0^{4r}\,4\,2\,0^{4r}\,0 .                       \tag{3}
~~~
These digits specify $N_r$ completely. For finite $S$ each copy contributes at least one factor of $13$ once $13^{4r}\ge D$, by (2). In particular this conclusion already holds when $13^{4r}\ge24M^2$.

For the full selector, the first digit $1$ gives the state $(11,8,5)^{\mathsf T}$. Its first coordinate is the coefficient residue. The matrices $T_d$ advancing this state by digit $d$ are the three-dimensional section matrices of the full modular period. We need only the identities below.
~~~math
 T_0=\begin{pmatrix}1&0&0\\7&8&0\\9&0&8\end{pmatrix},
 \quad T_0^4=I,\qquad
 U=T_0T_2T_4=\begin{pmatrix}0&7&0\\12&6&6\\5&12&4\end{pmatrix}.
~~~
In the field of thirteen elements one has $U^{42}=I$. Thus each word in (3) acts by $U$, and after $42r$ repetitions the first coordinate is still $11$. This proves (1). [Full coefficient states and digit matrices](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#positive-lower-density-at-the-single-prime-thirteen)

The test also recovers the numerical infimum by taking
~~~math
 h_r=\sup\{s\in(0,\ln\tau]:V_{N_r}(S_s)<42r\}.
~~~
At each fixed index all sufficiently small positive thresholds retain every size needed for its coefficient. One has $h_r\to h$. Indeed every positive $s\le h$ passes. For any fixed $s_0>h$ within the range, all selectors with $s_0\le s\le\ln\tau$ are contained in the one finite $S_{s_0}$ and have the common zero at thirty. The same bound on $D$ therefore excludes all these thresholds simultaneously for large $r$. This argument never requires valuations to be monotone in $s$.

## Divisibility for almost all indices following a drop

For finite $S$, let $L=2a+2$ and $\rho=13^{-L}$. Among $0\le n<13^k$, the number of occurrences of (2) in disjoint consecutive aligned blocks of $L$ digits has the binomial law with $\lfloor k/L\rfloor$ trials and success probability $\rho$. For each fixed $u>0$ this gives
~~~math
       \sum_{n\lt X}13^{-uV_n(S)}
       \ll_{S,u} X^{1-\delta},\qquad
       \delta=\frac{-\ln(1-\rho(1-13^{-u}))}{L\ln13}>0 .              \tag{4}
~~~
The bound first follows by taking the expectation at $X=13^k$, then using the next power of thirteen for an arbitrary $X$. In particular there are constants $c_S,\eta_S>0$ for which only $O_S(X^{1-\eta_S})$ indices below $X$ satisfy $V_n(S)\le c_S\ln X$. For example take $u=1$ and $c_S=\delta/(2\ln13)$ in (4). On the full branch, $169/183$ of the indices have valuation zero in natural density. A lower count $X^{1-o(1)}$ of indices with valuation $o(\ln X)$, along a single unbounded sequence, thus suffices at one fixed threshold. [Full residue frequencies](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#exact-residue-frequencies-of-the-full-series-modulo-thirteen)

## A sequence detecting a linear valuation per digit

There is a second deterministic sequence $J_r$ on which the sufficient estimate is just $V_{J_r}(S)=o(\ln J_r)$ along a subsequence. Start with digit $1$. For each $j=1,\ldots,r$ in order put $a_j=4\cdot2^{\lfloor v_2(j)/2\rfloor}$. Append $42$ copies of the word $`0^{a_j}\,4\,2\,0^{a_j}\,0`$. These lengths have bounded mean, while each prescribed length is exceeded at a positive proportion of indices. The full coefficient is always $11\bmod13$, by the same identity $U^{42}=I$.

For finite $S$ take $a=\lceil\log_{13}D\rceil$ and $k=\max(0,\lceil\log_2(a/4)\rceil)$. Every $j$ divisible by $2^{2k}$ has $a_j\ge a$, so
~~~math
      V_{J_r}(S)\ge42\lfloor r/4^k\rfloor .
~~~
The number of $j\le r$ of any given valuation $v$ is at most $r/2^v$, and $\sum_{v\ge0}2^{\lfloor v/2\rfloor-v}=3$. Thus $\sum_{j\le r}a_j\le12r$, giving $\log_{13}J_r\le1+42\cdot27r$. The indices tend to infinity. Consequently
~~~math
       \liminf_{r\to\infty}\frac{V_{J_r}(S)}{\log_{13}J_r}
       \ \ge\ \frac{1}{27\cdot4^k}
       \ \gg\ \frac{1}{(1+\ln M)^2} .
~~~
The last inequality uses $D\le24M^2$. At one fixed positive $s$, a lower limit of zero along this explicit sequence is therefore equivalent to $h\ge s$. The analogous statement for the median of $V_n(S)$ among $n<X$ follows from (4) and the full density $169/183>1/2$. In the full case that median is zero for all large $X$, and in the finite case it grows at least linearly in $\ln X$.

## Exact valuation at a fixed positive threshold

If $0<s\le(\ln2)/390$ is fixed and a first omission exists, then at all sufficiently large $r$,
~~~math
         V_{N_r}(S)=42r,\qquad 13^{-42r}Z_{N_r}(S)\equiv11\pmod{13}.     \tag{5}
~~~
The full coefficient has valuation zero for every $r$. The stated threshold needs only $G_m\ge2$ to ensure all sizes through $390$ survive. With the low-degree census the same conclusion holds for $0<s\le56\ln2/390$. Indeed an omission at $m\le390$ would force $d\ln2+m\ln M(P)<sm$ for a unit below the benchmark and hence of degree at least $56$. [Degree bound for the retained prefix](how-many-nonzero-partition-counts-the-retained-score-prefix-forces.md#what-the-integer-coefficients-detect-at-powers-of-thirteen)

For fixed finite $S$ put $t_0=42r$ and mark (2) around each core in (3), using the fixed $a=\lceil\log_p D\rceil$. Once $r$ is sufficiently large there is at least one unmarked digit between any two windows. A ghost of cost $j>0$ meets at most $\lceil j/2\rceil$ chosen windows, because every one it touches meets $[i-j,i-1]$ and there is a gap between them. If $j\ge2$ this is strictly less than $j$. Each term using such a ghost thus gets at least $t_0+1$ factors of $p$ from ghost costs and untouched windows together.

Sum the remaining terms by telescoping the two choices $j_i=0,1$ at each nonzero digit above position zero. Their sum is $B(x)$ times a product with one factor $C(x^{p^{c-1}})$ per low core position $c$, where $C(x)=B(x)^{4p}B(x^p)^{2p}$. Its constant term is $([x^0]B)([x^0]C)^{t_0}$ for all sufficiently large $r$. Indeed $p^{c_1-1}$ exceeds the absolute exponent bound of $B$, forcing exponent zero in that factor. After removing it, each successive gap $p^{c_{i+1}-c_i}$ exceeds the absolute exponent bound $30p(D-1)$ of $C$, forcing the next exponent to vanish in turn.

Since $B(x^p)^p\equiv B(x)^{p^2}\bmod p^2$, the constant term of $C$ equals $Z_{390}(S)\bmod169$. Also $Z_{390}(S)\equiv Z_{30}(S)=0\bmod13$ by Frobenius. Thus for every finite selector at a threshold through $\ln\tau$,
~~~math
       \frac{Z_{N_r}(S)}{13^{42r}}
       \equiv 24\left(\frac{Z_{390}(S)}{13}\right)^{42r}\pmod {13}
                  \qquad(r\ \text{sufficiently large}).                 \tag{6}
~~~

Both full coefficients needed in (5) are verifiable in degree $30$. Work modulo $y^{31}$ with $A(y)=\prod_{m=1,3,\ldots,29}(1+y^m)^{720}$ and $L(y)=\sum_{i=1}^{12}\binom{13}{i}y^i/13$. Multiplication gives $[y^{30}]A=26\bmod169$. For $j=1,3,\ldots,29$, the residues
~~~math
 720[y^{30}]\, A(y)L(y^j)/(1+y^{13j})\pmod {13}
 \quad\text{are}\quad
            10,3,7,4,12,8,8,6,12,10,2,0,7,10,12 .
~~~
Indeed $(1+x^m)^{13}=1+x^{13m}+13L(x^m)$. In the product for $Z_{390}$ modulo $169$, beyond the leading product only terms using one correction can survive. To reach degree $390$, the corrected size must be $m=13j$. Setting $y=x^{13}$ gives the displayed corrections, each contributing $13$ times its residue. Hence $Z_{390}(S_0)=117\bmod169$. If the prefix through $390$ survives, its quotient by $13$ is $9\bmod13$. Since $9^3=1\bmod13$, (6) gives (5).

## Four coefficients with exact total valuation at the benchmark

Let $`\mathcal B=\{30,33,37,41\}`$, $p=13$ and $L=15372$. For $b\in\mathcal B$ write $b=d+pe$ with $0\le d<p$. Define $N_{r,b}$ by starting with digit $1$ and appending $Lr$ copies of $`0^{4r}\,d\,e\,0^{4r}\,0`$ in reading order. Set $A_r=\sum_{b\in\mathcal B} Z_{N_{r,b}}(S_s)$. For every fixed $0<s\le\ln\tau$ and all sufficiently large $r$,
~~~math
             v_{13}(A_r)=\min_{b\in\mathcal B}V_{N_{r,b}}(S_s)
                 =\begin{cases}0&h\ge s,\\ Lr&h\lt s.\end{cases}           \tag{7}
~~~
In the full case $A_r\equiv5\bmod13$ for every $r$. In the finite case a fixed $b$ depending on the selector attains the minimum for every sufficiently large $r$.

For the full case the matrix for one word is $U_b=T_0T_eT_d$. Its orders for the four successive $b$ are $42,2196,2196,183$, all divisors of $L$. These can be checked by multiplying the matrices $T_i=(d_{13k+i-j})_{0\le k,j\le2}$ given by the coefficients $d_t$ of $(1-9z+9z^2-z^3)^{10}(1+z)^6$, taken as zero outside degrees zero through $36$. Since $T_0^4=I$ and the initial digit $1$ gives first coordinate $11$, all four coefficients equal $11\bmod13$. [The modular digit matrices](the-genus-and-coefficient-disagreements-of-the-partition-series-modulo-a-prime.md#positive-lower-density-at-the-single-prime-thirteen)

In the finite case every odd size through $249$ survives at the degree-ten benchmark and hence at all lower thresholds. The four $Z_b(S)$ therefore agree with the full values, all divisible by $13$. The disjoint-window proof with $d,e$ in place of $4,2$ gives $V_{N_{r,b}}\ge Lr$. The proof of (6) applies with $C(x)=B(x)^{dp}B(x^p)^{ep}$. For every $b\in\mathcal B$ and all large $r$ this yields
~~~math
             p^{-Lr}Z_{N_{r,b}}(S)
                \equiv24\bigl(Z_{pb}(S)/p\bigr)^{Lr}\pmod p.
~~~
At least one of the four quotients on the right is a unit, as the following coefficient calculation shows. [The retained prefix through 249](how-many-nonzero-partition-counts-the-retained-score-prefix-forces.md#what-the-integer-coefficients-detect-at-powers-of-thirteen)

For odd $j=21,23,\ldots,41$, put $y_j=1$ if $13j$ is omitted, and zero otherwise. In the following rows $c_b=Z_{pb}(S_0)/p\bmod13$ for the full odd selector $S_0$. With $y$ in increasing order of $j$, each row gives $Z_{pb}(S)/p\equiv c_b-w_b\cdot y\bmod13$, padding the row by zeros on the right.
~~~math
\begin{array}{c|r|l}
 b&c_b&w_b\\ \hline
 30&9&(2,0,7,10,12)
 \\ 33&7&(11,3,7,9,11,12,12)
 \\ 37&1&(2,6,0,12,11,9,3,11,4)
 \\ 41&9&(0,11,0,3,5,4,1,7,4,12,9)
\end{array}
~~~
Every omitted $m$ is at least $251$. Through degree $13b\le533$ the factor $(1+x^m)^{-24pb}$ correcting the full product has only its first two positive multiples of $m$ to consider. Both coefficients are divisible by $13$, so corrections from two different factors give zero modulo $169$. Once the correction is divided by $13$, the full product multiplying it may be read modulo $13$ and has support only on multiples of $13$, by Frobenius. Thus either correction requires $13\mid m$. The first possible such omitted size is $273$ and its double exceeds $533$, leaving only the linear term. It gives $w_{b,j}=24b[x^{b-j}]P_{S_0}(x)^b\bmod13$. All rows and the four initial zero residues follow by ordinary binomial multiplication. For width $v$ start with $a_0=1$, all other entries zero, then for each odd $m\le v$ replace
~~~math
      a_k\ \longleftarrow\ \sum_{i=0}^{\lfloor k/m\rfloor}
                               \binom{24v}{i}a_{k-mi}
                       \qquad(0\le k\le v)
~~~
using the previous array on the right. At $v=b$ reduce modulo $13$ and read $a_b$ and the $a_{b-j}$. At $v=13b$ reduce modulo $169$ and read $a_v/13$ using the least nonnegative representative.

The successive binary prefixes satisfying the vanishing equations for the first one, two and three rows are, respectively,
~~~text
00011   01011   10100   11100
0001100   1110001   1110010
000110001
~~~
The first line follows by taking the subset sums of $(2,7,10,12)$ equal to $9\bmod13$, leaving the second bit free. Each later line appends two arbitrary bits to each preceding word and retains equality in the next row. For the sole remaining prefix the fourth residual is $9-3-5-4-12y_{39}-9y_{41}$, which is nonzero for all four choices. Since $12\mid L$, each unit quotient raised to $Lr$ is one modulo $13$. Each of the four normalized contributions is consequently $0$ or $11$ and at least one is $11$. Their sum is nonzero modulo $13$, proving (7).
