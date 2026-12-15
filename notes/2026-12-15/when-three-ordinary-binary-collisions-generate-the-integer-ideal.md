# When three ordinary binary collisions generate the integer ideal

Fix a monic nontorsion unit polynomial $P$ that is irreducible over the rationals and divides a nonzero signed polynomial. Independently sample $r$ differences of pairs of fair length-$`n`$ binary words. In this note a **conditioned row** is such a difference conditioned to vanish at a root of $P$. Write $G$ for the monic gcd over $\mathbb Q[X]$ of all nonzero signed multiples of $P$ after stripping powers of $X$. For a nonzero sampled row strip the powers of $X$ and normalize the sign to obtain a monic polynomial $W_i$.

If $P$ itself has coefficients in $`\{-1,0,1\}`$, then

~~~math
 \lim_{n\to\infty}\Pr\!\big(\text{all rows nonzero and } (W_1,\ldots,W_r)=(P)\text{ in }\mathbb Z[X]\big)
   =\begin{cases}0&r=2,\\ \zeta(r)/\zeta(r-1)&r\ge3.\end{cases}         \tag{1}
~~~

In particular, three conditioned collisions give an integer polynomial Bézout identity for $P$ with limiting probability $\zeta(3)/\zeta(2)=0.73076\ldots$. Two already have rational gcd $P$ with probability tending to one. The change at three concerns recovery by integral combinations.

There is also a uniform degree version. Let the signed irreducible $P$ vary with $n$, put $d=\deg P$, let $s$ be its number of nonzero coefficients, and write

~~~math
                N=n-d,\qquad T=\frac{N}{(1+s(s-1))4^s}.
~~~

Formula (1) still holds along every such sequence with $N\asymp n$ and $T/(\log n\log\log n)\to\infty$. At the single width $n=d^2$ this includes $s\le\log_2d-(3/2+\delta)\log_2\log d$ for any fixed $\delta>0$ and large $d$. The conclusion concerns unbounded degrees with these signed witnesses.

For an arbitrary fixed $P$, call a prime $p$ good if the reductions of the normalized signed quotients $W/G$ have no common factor over $\mathbb F_p[X]$, taking all nonzero signed returns. Only finitely many primes can be bad. With probability tending to one the sampled rows have rational gcd $G$ when $r\ge2$. The limiting probability of having this gcd and having **exactly its reduction at every good prime simultaneously** is

~~~math
 \prod_{p\ {\rm good}}\frac{1-p^{1-r}}{1-p^{-r}}\qquad(r\ge2).            \tag{2}
~~~

In the fixed-source case the degree of $G$ and the finite exceptional set can depend on $P$. If all primes are good, (1) holds with $G$ in place of $P$. Indeed equality in all reductions gives the unit ideal for the quotients in $\mathbb Z[X]$. Their rational gcd is one, so the ideal contains a nonzero integer by Bézout over $\mathbb Q[X]$. It contains a monic polynomial, so the quotient ring is finite. Any proper ideal in this finite ring lies in a maximal ideal over some prime, contradicting the assumed reductions. Conversely an integral Bézout identity survives reduction. A signed $P$ supplies the quotient one itself in the definition of goodness.

The same full product holds at each fixed Salem minimal polynomial with Mahler measure below $\sqrt{2}$. The signed representation result expresses $P$ as an integral sum of Laurent signed multiples of $P$. After dividing by $P$ and clearing negative powers, the quotients generate an ideal containing a power of $X$. Since any trimmed nonzero quotient has unit constant term, there is no possible common irreducible factor over the rationals or over any prime field. Thus $G=P$ and every prime is good. The conclusion here is pointwise in the Salem polynomial. [Signed representations and the Laurent identity](when-signed-returns-detect-the-minimal-polynomial-modulo-two.md)

For a finite check at $P=X^2-X-1$, the exact two-row and three-row probabilities are respectively $416/1369$ and $9136/50653$ at width six, and $1450/3249$ and $19525/54872$ at width eight. Each signed row receives weight $`2^{\#\text{ zero coefficients}}`$ among the original pairs of binary words. At width six there are 148 pairs giving a return. The zero row accounts for 64, and the stripped nonzero quotients are $1,X^2+1,X^3+1,X^3-1$ with weights $64,16,2,2$. Every nonconstant quotient vanishes at one modulo two. Thus success requires all rows to be nonzero and at least one quotient to be one, giving $(84^r-20^r)/148^r$. At width eight the total return weight is 912. For each nonzero tuple, reduce the shifts of all other quotients modulo the first monic quotient and test by integer Hermite form whether they span the whole quotient ring additively.

## Finite collections of tests

Choose finitely many signed returns whose normalized gcd is $G$. Their quotients have rational gcd one, so an integral combination equals some nonzero integer $b$. Every prime outside the divisors of $b$ is good. Enlarge the collection at each good prime dividing $b$ until the quotients there have gcd one. Thus the same fixed finite collection works at every good prime.

For a finite collection of pairs $(p,Q)$ with $p$ good and $Q\ne X$ monic irreducible modulo $p$, consider a conditioned row before stripping its initial zeros or normalizing its sign. Its quotient by $G$ tends to the uniform distribution on the product of the residue fields. Indeed shifts of the fixed witness quotients span this entire product additively, by goodness and the Chinese remainder theorem. A nontrivial additive character detects at least one witness shift. The image of $X$ is invertible, so that same detection occurs at a positive density of disjoint shifts for this fixed product. Switching between the two binary patterns of the witness preserves the conditioning and damps the character exponentially in $n$. This uses the disjoint-switch estimate in (2) of the rational gcd proof, with increments now given by the witness divided by $G$. Fourier inversion proves uniformity. For a varying signed $P$ use its singleton witness, with quotient one at every prime. The period of $X$ in a fixed product is fixed, and the exchange estimate at a positive proportion of starts gives exponential decay in $T$. Stripping powers of $X$ and normalizing signs preserves the divisibility events at all $Q\ne X$. [Conditional switch estimate and rational gcd theorem](the-common-integer-factors-of-two-random-binary-collisions.md)

Consequently any finite collection of common-factor exclusions has limiting probability $\prod_{(p,Q)}(1-p^{-r\deg Q})$. At a fixed prime the product over all monic irreducibles is $1-p^{1-r}$ by unique factorization and the series $1/(1-pz)$ for monic polynomials over $\mathbb F_p$. Omitting $X$ divides this by $1-p^{-r}$. For $r=2$ the product over good primes is zero, already proving (2) by finite upper bounds. For $r\ge3$ the product is positive. The content of the infinite-prime estimate is that no probability disappears as the tests are exhausted. It suffices to control the first three rows.

## The order of a root and the dimension of a stabilizer

For a fixed source let $w,s$ be the maximum width and number of nonzero coefficients in the chosen finite set of witnesses, and put $N=n-w+1$ and $T=N/((1+s(s-1))4^s)$. Thus $N,T\asymp_P n$. In the varying case use the $N,T$ above. Write $U$ for a conditioned, unstripped difference divided by $G$. For a good pair $(p,Q)$ let $K=\mathbb F_p[X]/(Q)$, $f=\deg Q$, $a=X\bmod Q$, $t=\mathop{\rm ord}(a)$, and let $u(p,Q)$ be the probability of $U(a)=0$.

Choose a witness for which the quotient has nonzero value $b$ at $a$. For every additive character $\chi:K\to\mathbb R/\mathbb Z$ the switch estimate gives

~~~math
     |\mathbb E e^{2\pi i\chi(U(a))}|\le e^{-2TF(\chi)/N},\qquad
     F(\chi)=\sum_{j=0}^{N-1}\|\chi(ba^j)\|^2 .                        \tag{3}
~~~

Here the norm denotes distance to the nearest integer. Within each translate of the occupied sites of the witness, switching the two complementary binary patterns preserves the conditioning. The disjoint-support estimate and coloring argument give (3) since $`1-|\cos \pi v|\ge2\|v\|^2`$. Hölder on consecutive groups of $k$ shifts also bounds every atom by $(p^{-1}+C\sqrt{k/T})^k$ for $1\le k\le\min(f,N)$. The $k$ character coordinates on each group are independent uniform multiples of $1/p$, so summing the Gaussian tails gives the stated bound with absolute $C$. [Conditional switch estimate](the-common-integer-factors-of-two-random-binary-collisions.md#a-bound-using-only-the-width-and-size-of-signed-relations)

For **every** $f\le N$ one has with absolute constants

~~~math
        u(p,Q)\le p^{-9f/10}+\frac{C}{\sqrt T\min(t,N)}
                                      +C e^{-c_1T}.                      \tag{4}
~~~

To prove this put $`S_v=\{\chi:F(\chi)\le v\}`$ and $c=1/320$. If a coset of an $h$-dimensional subgroup of the additive dual lies in $S_{cN}$, each full group of $f$ consecutive powers contains at least $h$ elements outside its annihilator: those powers times $b$ form a basis of $K$. At each such element the mean squared phase over the coset is at least $1/16$, since the phase is uniform on the grid of spacing $1/p$. The same estimate applies at two. As $\lfloor N/f\rfloor\ge N/(2f)$, this gives $h\le32cf=f/10$.

On $S_{cN}$ the real part of $\sum_{j<N}e^{2\pi i\chi(ba^j)}$ exceeds $N/2$. By Parseval its squared mean over the dual counts the ordered pairs of equal powers, at most $2N^2/\min(t,N)$. Hence $|S_{cN}|/|K|\le8/\min(t,N)$. For $0\le v\le cN-1$ put $\ell=\lfloor\sqrt{cN/(v+1)}\rfloor$. The triangle inequality gives $\ell S_v\subseteq S_{cN}$. Its stabilizer has size at most $p^{f/10}$ by the coset bound. Kneser's theorem gives $|\ell S_v|\ge\ell|S_v|-(\ell-1)p^{f/10}$, so

~~~math
     \frac{|S_v|}{|K|}\le p^{-9f/10}
                   +\frac{C}{\min(t,N)}\sqrt{\frac{v+1}{N}} .
~~~

Integrate against $`(2T/N)e^{-2Tv/N}\,dv`$ in (3). The remaining tail beyond $cN-1$ is $O(e^{-c_1T})$. This proves (4). [Order and character-level estimates](multiplicative-order-bounds-for-three-random-returns-at-large-primes.md#the-character-level-sets) · [Kneser's addition theorem](https://arxiv.org/abs/1303.3539)

## The prime tail for three rows

First remove the event that a row is zero or that the first two stripped rows have rational gcd larger than $G$. It has probability $o(1)$ for fixed sources by the rational gcd theorem. For varying signed $P$ the zero-row estimate and binary gcd total-variation theorem hold when $T/\log n\to\infty$. Any common monic factor of the two stripped integral quotients has unit constant term and reduces modulo two to a common divisor of the same degree outside $X$. Thus the probability of a common rational factor of degree greater than $j$ is $O(2^{-j})+o(1)$, by the binary gcd law for two rows. At degrees at most fixed $j$ there are only finitely many possible monic integer factors: every root of a signed row has modulus less than two. The rational switch bound with one independent direction gives $O_j(T^{-1})$ for the two rows to share one of these factors. Let $j$ tend to infinity. [Uniform binary gcd law](the-parity-gcd-of-independent-native-binary-returns.md) · [Rational factor bound](the-common-integer-factors-of-two-random-binary-collisions.md#a-bound-using-only-the-width-and-size-of-signed-relations)

On the complementary event the Sylvester matrix of the first two stripped signed rows has a nonzero minor of full rational rank with log absolute value at most $n\log(2n)$ by Hadamard. At a prime with extra gcd degree $e_p$ the minor is divisible by $p^{e_p}$ by Smith normal form: the full matrix loses $e_p$ ranks on reduction, since the rows are monic. Thus their candidate pairs with additional common factor $Q$ satisfy

~~~math
                \sum_{(p,Q)\ {\rm candidates}}f\log p\le n\log(2n).      \tag{5}
~~~

A constant quotient has no extra factors. Degrees $f>N$ supply at most $O(\log n)$ candidates since $N\asymp n$. On the third row take $k=\lfloor\log n\rfloor$ in the grouped bound after (3), which gives at most $(3/5)^k$ for each at large $n$. This disposes of those degrees; for the single signed witness they cannot occur.

For $f\le N$ we need distinguish only the two main terms of (4). Since $T/(\log n\log\log n)\to\infty$ and $T\le n$, its exponential error is absorbed even by $1/(N\sqrt T)$. Where $p^{-9f/10}\ge1/(\sqrt T\min(t,N))$, union over all pairs before exposing any row. There are at most $p^f$ factors of degree $f$, so the three-row cost is at most $C p^{-17f/10}$ per $p,f$. These bounds are summable over all primes and degrees, and their tail tends to zero outside growing finite rectangles.

At every other pair the single-row cost is at most $C/(\sqrt T\min(t,N))$. For $t\le N$, at least one of the first two quotients has no rational factor $\Phi_t$. Expose just that row and sum over the two possible choices, keeping the other two independent. Its resultant with $\Phi_t$ is a nonzero integer and yields the candidate bound

~~~math
          \sum_{(p,Q)\ {\rm at\ order}\ t} f\log p
                               \le C_G\varphi(t)\log n .                 \tag{6}
~~~

Each residue factor contributes its degree to the prime valuation, by the nullity of multiplication by the quotient on $\mathbb Z[X]/\Phi_t$. For a varying signed irreducible nontorsion $P$ the constant is one: $\Phi_t$ never divides $G=P$, the signed numerator has magnitude at most $n$ at each primitive root, and the denominator contributes a nonzero integral norm. At a fixed source, differentiation at primitive roots when $\Phi_t$ divides $G$ gives $C_G=1+\deg G$. [Cyclotomic resultant bound](multiplicative-order-bounds-for-three-random-returns-at-large-primes.md#small-orders-at-all-large-primes-from-a-single-exposed-row)

Every candidate at order $t$ has $f\log p\ge\log(t+1)$ since $t\mid p^f-1$. Each requires two further hits, of probability at most $C/(Tt^2)$. Summing (6) over every order through $N$ gives total cost

~~~math
  O\!\left(\frac{C_G\log n}{T}
         \sum_{t\le N}\frac{\varphi(t)}{t^2\log(t+1)}\right)
              =O\!\left(\frac{C_G\log n\log\log(3n)}{T}\right)=o(1).
~~~

For $t>N$ the same degree-price inequality gives $f\log p>\log N$, so (5) now offers $O(n)$ candidates over **all** primes. The third row costs $O(1/(N\sqrt T))$ at each one, giving total probability $O(1/\sqrt T)$. This proves exhaustion of the prime and degree tests and hence both limiting probabilities.

## Retaining the full exponential-rate question

Let $b_n$ be any prescribed real sequence tending to infinity, however slowly. Draw three unconditioned independent differences of pairs of ordinary binary words. Require each to be nonzero, and require their stripped rational gcd to have exactly one noncyclotomic irreducible factor with multiplicity one. Additionally require that **at every prime larger than $b_n$ the modular gcd is exactly the reduction of that rational gcd**. Call this event $A_n$. Without knowing a source in advance, these tests take only finite work on each sample. After dividing out the rational gcd, an integer Bézout multiple of one, obtained by clearing denominators, contains all primes that could fail.

Then $\lim_n -n^{-1}\ln\Pr(A_n)=3\gamma$, where $\gamma$ is the infimum of the ordinary two-word collision rates at nontorsion units. In particular the positivity problem survives the simultaneous all-prime restriction.

For the upper probability bound even the event of any common nontorsion factor has rate at least $3\gamma$. Choose $H_0$ so large that $2I(H_0)>3\gamma$, possible since $\gamma<\ln(6/5)$ and the binary atom rate $I$ increases to $\ln2$. Above this measure cutoff expose one nonzero row and test its at most $n$ candidate factors in the other two independent rows. Below it the number of irreducibles of degree at most $n$ and bounded Mahler measure is $\exp(o(n))$, and each costs at most $\exp(-3n\gamma)$ in the three rows since its single-row collision probabilities are supermultiplicative. [Subexponential bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

For the lower probability bound take a fixed source approaching $\gamma$ whose forced rational gcd $G$ has exactly one simple noncyclotomic factor, as proved in the two-row reduction. Condition all three rows to return there. The two-row rational gcd result and the prime-tail estimates above show that $A_n$ has conditional probability tending to one: the fixed bad primes eventually lie below $b_n$, and the probability of any accidental characteristic beyond a growing bound tends to zero. The cost of obtaining the three native returns has exponent three times this source's collision rate. Taking the infimum proves the formula. The argument also allows an independent prescribed diverging cap on the degree of the single noncyclotomic factor. A uniform positive rate for obtaining a return is still open. [Exact factor selection and binary growth](the-common-integer-factors-of-two-random-binary-collisions.md#a-counting-problem-with-exactly-one-noncyclotomic-factor)
