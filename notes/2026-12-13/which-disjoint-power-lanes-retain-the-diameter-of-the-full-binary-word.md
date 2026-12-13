# Which disjoint power lanes retain the diameter of the full binary word

Let $m=\lceil\log_2p\rceil$, $s=\lfloor m/2\rfloor$, and $\mathrm{ord}_p(x)>2m^2$. Write $\Delta_w(y)$ for the undirected diameter of $C_p$ using as steps the differences of binary subset sums on the first $w$ powers of $y$. Set $L=\ln\Delta_m(x)$. Work along any sequence satisfying
```math
     \ln\Delta_s(x)/\ln m\longrightarrow\infty,\qquad
                     L\ge\tfrac12\ln\Delta_s(x).
```
A single nontorsion algebraic unit $\alpha$ accounts for the complete ordinary binary partition of the original word. Its degree $d$ is comparable to $m/L$, and $H=\ln M(\alpha)\le(2/3+o(1))\ln2$. For $q\ge1$ put $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. This index can be measured on disjoint subsets of the original tape.

In fact, simultaneously for strides up to any $q_{\max}=o(L)$ and either lane length $w=\lfloor m/q\rfloor$ or $\lceil m/q\rceil$ occurring in the tape,
```math
  \ln\Delta_w(x^q)=\frac{e_q\ln p-qwH}{d}
                            +O(\ln m+qH/e_q).                            \tag{1}
```
Starting at any residue class of the index only multiplies every step by a nonzero scalar. If $q_{\max}=o(L/\ln m)$, the following integer rounding recovers **every** such index at all sufficiently large primes:
```math
 e_q=1+\mathop{\mathrm{round}}\!
       \left(\frac{\ln\Delta_w(x^q)-\ln\Delta_m(x)}
                         {2\ln\Delta_s(x)-\ln\Delta_m(x)}\right).          \tag{2}
```
Thus one can identify on the original finite group which strides change the number field. In particular, for a degree-preserving stride $q$ one lane alone has diameter between $\Delta_m(x)$ and $\Delta_m(x)m^C\exp(CqH)$ for an absolute $C$. A stride with $e_q>1$ incurs an additional term $(e_q-1)\ln p/d$ in the log diameter. These conclusions concern each individual lane, without any independence assumption between different lanes.

There is a sharper consequence on the range $\ln\Delta_s(x)\asymp(\ln m)^4$. Put $Q=\lceil\ln m/H\rceil$. Apart from $O(\ln(2d)/\ln Q)$ primes $q\in[Q,2Q]$, all the following hold at **every** eligible prime satisfying the diameter hypotheses, for the same $x$ and simultaneously on each of the $q$ disjoint lanes.

- Every lane has diameter between $\Delta_m(x)$ and $m^C\Delta_m(x)$.
- All digit words with digits from zero to $\lfloor m^{1/3}\rfloor$ on that lane have distinct evaluations in the original prime cycle. In particular every remaining bit is independently decodable from its lane endpoint.
- At any sequence with $H\to0$, the exceptional proportion of prime strides in the displayed interval is $O(H)$.

The choice of $Q$ quantifies how many original sites an individual lane retains. Its length is of order $mH/\ln m$. A near-counterexample permits deletion of all the other sites while keeping a polynomial factor in the full-word diameter. At each such stride any equality between two distinct original binary words involves at least two residue classes of sites. The numerical lower bound on the original support obtained from one injective lane is $2^w$. A fixed positive exponent per original site remains unproved.

## Comparing the recurrences at the two widths

The full-word inverse gives a marked irreducible unit polynomial $P$ for $\alpha$, an upper diameter bound $d(L-O(\ln m))\le\ln p-mH$, and the native grid gives $d(L+O(\ln m))\ge\ln p-mH$. The previous diameter-ratio bound, with the actual $H$ in its right side, gives $H\le(2/3+o(1))\ln2$. In particular $\ln p-mH\gg m$, and $d\asymp m/L$. The full-width norm bound transfers all original binary comparisons. [Full and half diameter comparison](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#the-exact-diameter-change-when-the-word-doubles-in-length)

Let $A$ be the primitive minimal polynomial of $\alpha^q$. Its degree is $D=d/e_q$, its logarithmic Mahler measure is $H_A=qH/e_q$, and $A(x^q)=0\bmod p$. Indeed each conjugate of $\alpha^q$ has exactly $e_q$ preimages among the embeddings of $\mathbb Q(\alpha)$, and $P$ divides $A(T^q)$ in $\mathbb Z[T]$. The general diameter estimate used below also permits a shorter width $w$, subject to
```math
        w/D\to\infty,\qquad wH_A\le(1-c)\ln p,\qquad
            D(\ln m+H_A)=o(m),\qquad w\le m,                             \tag{3}
```
for a fixed $c>0$. Under (3),
```math
             \ln\Delta_w(x^q)=\frac{\ln p-wH_A}{D}
                                     +O(\ln m+H_A).                      \tag{4}
```
All constants may be chosen uniformly in a family satisfying (3) with a common $c$. For the stated lane lengths and $q=o(L)$, the three asymptotic conditions follow from $D\le d\asymp m/L$, $q w=m+O(q)$ and the fixed slack in $H$. They also apply at $q=1$ and $w=s$.

For the lower bound in (4), at radius $k$ the native signed-digit sums lie at each conjugate $z$ in a disk or interval of radius $kw\max(1,|z|)^w$. Two algebraic integers in a common real-coordinate grid cell of side $1/3$ must coincide by their difference norm. Thus $p\le(Ckw)^D\exp(wH_A)$ when $k=\Delta_w(x^q)$, since every modular endpoint occurs among these reductions. Write $L'=\ln\Delta_w(x^q)$. The bound gives $L'\gg_c m/D\gg\ln m$ under (3).

With $K=2(\Delta_w(x^q)-1)$, the sums of $K$ independent copies of the unsigned binary support miss a residue. This follows by translating the ball of radius $\Delta_w(x^q)-1$ using the complement of each binary word. As in the full-word inverse, use a law at each site that is the sum of $m$ independent uniforms through $\lfloor K/m\rfloor$. Fourier inversion at the missed residue supplies a nonzero frequency of total modulus at least $1/(p-1)$. The geometric sum for each individual uniform then bounds every centered phase by $O(m e^{-L'})$.

Use $u=\lceil3\ln p/L'\rceil$ consecutive sites with digits through $\lfloor e^{L'/2}\rfloor$. For large $m$ the number of these words exceeds $p$. Their collision gives an integral modular relation with nonzero end coefficients after trimming initial zeros. The relation and every available shift unwrap on the centered phases because $O(u m e^{-L'/2})<1$. Here $u=O_c(D)=o(w)$. The nonzero end coefficients give a rational bilateral extension of the segment. Its primitive minimal recurrence $J$ has degree $j<u$ and $J(x^q)=0\bmod p$. The rank-one determinant pencil gives
```math
       (w-2j+1)\ln M(J)\le\ln p-j(L'-O(\ln m)).                        \tag{5}
```
In particular $\ln M(J)=O(m/w)$. [Rank-one pencil proof](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#one-nontrivial-character-forces-a-bounded-degree-unit)

Take an irreducible factor $U$ of $J$ vanishing at $x^q$. If $U$ and $A$ are distinct, their nonzero integer resultant is divisible by $p$. On the other hand, the discriminant product identity and Hadamard on the combined Vandermonde give
```math
  \ln|\mathop{\mathrm{Res}}(A,U)|
    \le (D+\deg U)
            \big(O(\ln m)+H_A+\ln M(U)\big)=o(m).
```
Indeed the primitive irreducible factors have nonzero integer discriminants, and the Vandermonde row bounds multiply to at most $h^{h/2}(M(A)M(U))^{h-1}$ after accounting for leading coefficients, with $h=D+\deg U$. The last equality follows from (3), $j=O_c(D)$, and $`D\,m/w=o(m)`$. This contradicts divisibility by $p$. Hence $A$ divides $J$, $j\ge D$ and $M(J)\ge M(A)$. Insert this lower bound into the left side of (5). After allowing $2jH_A$ for the width lost in the pencil and using $L'\gg_c m/D\gg H_A+\ln m$, one obtains $D(L'-O(\ln m)-2H_A)\le\ln p-wH_A$. This proves (4). [Resultant bound for varying irreducibles](when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#the-two-thresholds-without-a-coefficient-restriction)

Taking $q=1$ at widths $s,m$ shows that the denominator of (2) is $(\ln p)/d+O(\ln m)$, including the parity error $O(H/d)$. The numerator from (1) is $(e_q-1)(\ln p)/d+O(\ln m+qH/e_q+qH/d)$. The error after division and subtraction of $e_q-1$ is $O((e_q\ln m+qH)/L)$. Since $e_q\le q$ and $H<\ln2$, this tends uniformly to zero throughout the range of (2).

## Many simultaneously injective lanes

Dobrowolski's theorem gives $H\gg (\ln\ln(4+m)/\ln(4+m))^3$ here, since $d\le m$ and the bounded degrees are included by finiteness. Consequently $Q=o(L)$ on the fourth-log-power diameter range. Except for $O(\ln(2d)/\ln Q)$ primes in $[Q,2Q]$, the extension index $e_q$ equals one. To see the count, if $e_q=q$ then $q\mid d$. If $1<e_q<q$, the relative norm of $\alpha$ over $\mathbb Q(\alpha^q)$ yields a root in the smaller field of $T^q-\alpha^q$, using coprimality of $e_q,q$. Its quotient with $\alpha$ is a primitive $`q`$th root of unity in the larger field. Thus the product of the primes in the first class divides $d$, and the product of the $q-1$ in the second class is the degree of a cyclotomic subfield and is at most $d$. Dividing by the number of primes in the interval gives an exceptional proportion $O(\ln(2d)/Q)=O(H)$. [Prime strides preserving the field](../../solved-conjectures/research/lehmer-mahler-measure/prime-strides-with-nearly-all-binary-positions-independent.md#the-exceptional-prime-strides-of-a-single-unit) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

At a retained prime stride, $H_A=qH$ lies between $\ln m$ and $2\ln m+O(1)$. The starting scalar of a lane has no effect on its endpoint equalities or its diameter. Formula (1) with $e_q=1$ and the full-width profile show $\ln\Delta_w(x^q)=L+O(\ln m)$. The lane steps after scalar multiplication are a subset of the original signed-word steps, giving the lower comparison $\Delta_w(x^q)\ge\Delta_m(x)$.

A nonzero signed digit difference on the lane has width $w\le m$ and coefficients of absolute value at most $m^{1/3}$. Its Mahler measure is at most $m^{1/3}\sqrt w<m$ for large $m$, by the circle mean-square bound and Jensen's inequality. It cannot vanish at $\alpha^q$, since $M(A)=e^{qH}\ge m$. View the same disagreement as a difference polynomial in $\alpha$ on the original sites, multiplying by the common nonzero monomial at the lane start if necessary. Its absolute nonzero norm is at most $(m^{4/3})^d e^{mH}<p$, since $d\ln m=o(m)$ and $H\le(2/3+o(1))\ln2$. Thus all these digit words are distinct at $x^q$ as asserted.

## Reading a fresh full word at a retained stride

At the same retained prime strides there is a contrast in width with a uniform finite-field bound. Using a fresh **full** $m$-site word at $x^q$ gives
```math
                    \Delta_m(x^q)\le m^{C_0},                            \tag{6}
```
with an absolute $C_0$ at every sufficiently large eligible prime in the stated diameter range. On one set of rational primes of relative density one, all these same words also satisfy
```math
          |S_m(x^q)|\ge p\exp\big(-C_1m/\ln m\big).                     \tag{7}
```
The bits in (7) extend beyond the original tape, while all the injective lanes and their large diameters above lie in it. At a sequence with $H\to0$, the original full-word fraction $m^{-1}\ln|S_m(x)|$ tends to zero by the integral grid upper bound, but a fraction $1-O(H)$ of the prime strides in the specified interval has almost maximal full-word support exponent on these primes.

For (6), let $L'=\ln\Delta_m(x^q)$ and suppose $L'>C_0\ln m$. Repeat the full-width inverse with $u=\lceil3\ln p/L'\rceil$. It produces a primitive recurrence $J$ of degree $j=O(m/(C_0\ln m))$ with $\ln M(J)\le\ln2+o(1)$ by (5). In fact $M(J)<2$ for large $C_0$ because the factor $j(L'-O(\ln m))$ on the right dominates the loss of $2j-1$ sites. Its marked irreducible factor $U$ cannot equal $A$, since $\ln M(A)\ge\ln m$. Their common modular root requires a resultant divisible by $p$, while the combined Vandermonde bounds its log by
```math
      O((d+j)\ln m)\le o(m)+O(m/C_0).
```
Here $d\ln m=o(m)$ and $\ln M(A)\le 2\ln m+O(1)$ uniformly. The two absolute implied constants permit $C_0$ sufficiently large to contradict $\ln p\sim m\ln2$. Thus the full-word diameter is polynomial.

For (7), on the dyad $2^{m-1}<p<2^m$ consider every nontorsion monic irreducible $P$ of measure below two and degree at most $m$ and every $q\le m$ with $\ln M(\alpha^q)>(\ln m)/2$. These labels number $\exp(O(m/\ln m))$ by the bounded-measure polynomial census. On each label and stride draw two independent fair binary words and let $F$ be their signed difference polynomial. If $F\ne0$, Jensen's inequality precludes $F(\alpha^q)=0$, since $M(F)\le\sqrt m$. Its nonzero integral norm has logarithmic magnitude at most $d\ln m+qmH=O(m^2)$ and therefore has at most $O(m)$ dyadic prime divisors. Sum the probability of the divisibility event for $F\ne0$ over all dyadic primes, strides and labels. Its total is at most $\exp(O(m/\ln m))$. At every prime except a vanishing proportion of the dyad, each individual event thus has probability at most $2^{-m}\exp(C_1m/\ln m)$, taking $C_1$ sufficiently large. This follows by Markov and the dyadic prime count $\asymp2^m/m$. At every scalar root the true collision probability is at most this bound plus $2^{-m}$ from $F=0$. Cauchy–Schwarz bounds the support below by its reciprocal. Every retained stride and its label qualify, proving (7). [Bounded-measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## How many of the disjoint lane displacements actually cancel together

Suppose $H\to0$ in the fourth-log-power diameter range. Draw two independent ordinary fair words conditioned to have the same full endpoint. Let $Y=|S_m(x)|$. Simultaneously for all retained prime strides, with conditional probability tending to one the number of lanes having identical endpoints in the two words is at most
```math
                   (1+o(1))\frac{q}m\log_2 Y+1=O(\ln m).                \tag{8}
```
Thus in a typical genuine coincidence one must cancel nonzero displacements on all but $O(\ln m)$ of the $q\asymp\ln m/H$ lanes. The assertion concerns conditioned independent pairs, so collision fibers are weighted by their squared probabilities.

Indeed $\ln Y\le mH+O(d\ln m)$ by the grid bound, and $\ln Y\ge m I(H)$ by the finite native atom bound and transfer. Since $I(H)/H\to1$, $d\ll m/(\ln m)^4$ and $H\gg(\ln\ln m/\ln m)^3$, it follows that $\ln Y=(1+o(1))mH$. The probability of conditioning is at least $1/Y$ by Cauchy–Schwarz. For each retained stride an endpoint match in one lane is exactly a bitwise match there. Before conditioning, matches on disjoint lanes are independent, each of probability at most $2^{-\lfloor m/q\rfloor}$. If at least $k$ lanes match then a union bound followed by conditioning gives probability at most $Y2^q2^{-k\lfloor m/q\rfloor}$. Take $k=\lceil(1+1/\ln m)\log_2Y/\lfloor m/q\rfloor\rceil$. The conditional bound summed over all strides is at most $`2Q\,2^{2Q}Y^{-1/\ln m}=o(1)`$ since $Q$ is polylogarithmic and $\ln Y\gg m(\ln\ln m/\ln m)^3$. The two words themselves agree with conditional probability at most $Y2^{-m}=o(1)$. Finally $q/m=o(1)$ uniformly, so replacing $\lfloor m/q\rfloor^{-1}$ by $(q/m)(1+o(1))$ proves (8). [Finite native ordinary atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
