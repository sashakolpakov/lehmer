# An Abel mean that bounds the last degree to check

Fix a rational threshold $1<\lambda<2$. There is a degree generating function $F_\lambda(z)=\sum_{N\ge1}a_Nz^N$ with exactly computable integer coefficients $0\le a_N\le N$. A single finite upper bound on its normalized Abel mean gives a genuine finite degree calculation. Specifically, put

~~~math
                    C_\lambda=\liminf_{r\uparrow1}(1-r)F_\lambda(r).
~~~

If $C_\lambda\le C<\infty$, every nontorsion unit of measure below $\lambda$ has a nontorsion unit of at most the same measure in degree at most $\lfloor C/2\rfloor$. Searching those degrees suffices for a global positive lower bound. The finite computation requires neither an onset for the asymptotic estimate nor a convergence rate. In fact the Abel limit exists in $[0,+\infty]$. A finite limit is rational and the coefficients are then eventually periodic. A proved polynomial-coefficient recurrence for these integers would give a terminating algorithm to compute the limit and the cutoff.

At $\lambda=59/50$ the contribution from the class of stable degree at most 55 has Abel limit **exactly 20**. Any nontorsion unit of smaller measure than Lehmer's number $\tau$ would force the full limit to be **at least 132**. Thus even a proof that $(1-r)F_{59/50}(r)$ stays below $132-\epsilon$ along some sequence $r\uparrow1$, for any $\epsilon>0$, would prove the sharp bound $M\ge\tau$. The unrestricted upper estimate remains open.

## The coefficients

For each monic irreducible nontorsion unit polynomial $P=\sum b_iT^i$ of degree $N$, define

~~~math
 g(P)=\gcd\{i>0:b_i\ne0\},\qquad d(P)=N/g(P).
~~~

Thus $P(T)=B(T^{g(P)})$ for a uniquely determined monic irreducible $B$ of degree $d(P)$ whose positive exponents have gcd one. Set $b(N)=\min(N,\lfloor\sqrt{200N}\rfloor)$. This cap agrees with $N$ through degree 200, grows to infinity, and is sublinear. Write $\Delta_m(P)$ for the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{m-1}P$, with $\Delta_0=1$, and $R_m(P)=\Delta_m(P)/\Delta_{m-1}(P)$. Define

~~~math
       a_N=\min\left(b(N),          \sum_{\substack{\deg P=N\\ R_{N^2}(P)<\lambda^2}} d(P)^2\right).
                                                        \tag{1}
~~~

The sum runs over all of the irreducibles specified above. Repeated patterns of exponents are essential. The index $N^2$ and the rational threshold make acceptance an integer comparison. Indeed $R_m(P)\ge M(P)^2$, so it suffices to enumerate $|b_i|\le\lambda\binom Ni$. The Gram inequality follows by minimizing the squared coefficient norm of $PQ$ over monic $Q$ of degree $m-1$ and using Parseval and Jensen. For fixed $B$ the ratio $R_m(B)$ decreases to $M(B)^2$. Adding a preceding shift decreases the distance to the earlier span, and the finite Gram estimate proves convergence. [Gram inequalities and finite error bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For $P(T)=B(T^k)$ of degree $N=dk$, ordering the shifts by their residues modulo $k$ splits the Gram matrix into orthogonal blocks. At index $N^2$ they all have size $d^2k$ and at index $N^2-1$ just one block loses its final row and column. Hence

~~~math
                         R_{N^2}(B(T^k))=R_{d^2k}(B).              \tag{2}
~~~

In particular a fixed $B$ with $M(B)<\lambda$ passes for all sufficiently large $k$ for which $B(T^k)$ is irreducible. At any fixed $0<r<1$, truncating the normalized mean after $J$ terms costs at most $r^{J+1}(J+1+r/(1-r))$, since $a_N\le N$.

## How one unit contributes to infinitely many degrees

Take any nontorsion unit of log measure $H< s=\log\lambda$. Among all nontorsion units with log measure at most $H$, choose one $\alpha$ of smallest degree $d$, and then of smallest log measure $h$ in that degree. This second choice exists by the coefficient bound. Write $K=\mathbb Q(\alpha)$.

Distinct conjugates of $\alpha$ have nontorsion quotients. Otherwise partition the conjugates by their quotients being roots of unity. Galois conjugation is transitive on the classes, all of the same size $m>1$. The product in a class equals $\alpha_i^m$ times a root of unity for any member $\alpha_i$. Distinct classes give products with nontorsion quotient. These products form the full orbit of a unit of smaller degree and the same measure, contradicting the choice. It follows that every positive power of $\alpha$ still has degree $d$. Moreover neither $\alpha$ nor $-\alpha$ is a prime power in $K$. An in-field $`q`$th root of either sign is a unit generating $K$ with log measure $h/q$.

For $j\ge1$ let $B_j^+$ and $B_j^-$ be the minimal polynomials of $\alpha^j$ and $-\alpha^j$. They have degree $d$, log measure $jh$, and exponent gcd one. An exponent gcd above one would introduce a root-of-unity quotient. The two signs give distinct orbits for the same reason, and different $j$ have different measures. For **every** $k$ coprime to $j$, both $B_j^\pm(T^k)$ are irreducible. Indeed if $\pm\alpha^j$ were a $`q`$th power in $K$ for a prime $q\mid k$, Bézout applied to $j,q$ would make one of the signs of $\alpha$ a $`q`$th power there. The exceptional obstruction for $4\mid k$ is $\pm\alpha^j=-4b^4$, making one sign of $\alpha^j$ a square. Here $j$ is odd, giving the same contradiction. The binomial irreducibility theorem over $K$ and the degree tower prove the assertion. [Vahlen–Capelli binomial criterion, Lang, *Algebra*, VI.9.1](https://web.math.utk.edu/~finotti/s12/m552/Lang-Algebra-V-VI.pdf#page=77)

Fix an integer $L\ge1$ with $Lh<s$. All $2L$ polynomials contribute their weight $d^2$ at every sufficiently large $N=dk$ with $(k,j)=1$ for the corresponding $j$. Since $b(N)\to\infty$, eventually the cap leaves room for the entire selected family, even if other polynomials also pass. The Abel mean of a periodic sequence equals its period mean, by summing its geometric series. Coprime $k$ have density $\varphi(j)/j$ among the multiples indexed by $k$, and multiples of $d$ have density $1/d$. Thus

~~~math
                    C_\lambda\ \ge\ 2d\sum_{j=1}^{L}\frac{\varphi(j)}j .
                                                               \tag{3}
~~~

In particular $L=1$ proves the degree cutoff $d\le C/2$. To perform the finite calculation enumerate nontorsion units up to that degree with the coefficient bound in (1). Take the smallest of $\lambda$ and their measures, using $\lambda$ for an empty list. Every input with measure below $\lambda$ has a representative of at most that measure on this list. This returns the smaller of $\lambda$ and the global infimum.

There is also an explicit bound without enumeration. The product formula for $\varphi(j)/j$ gives
$\sum_{j\le L}\varphi(j)/j\ge L(1-\sum_{q\ {\rm prime}}q^{-2})\ge L/2$. For the last inequality keep $1/4$ for the prime two and bound each remaining term using $(2i+1)^{-2}<1/(4i(i+1))$. With $L=\lceil s/h\rceil-1$ in (3) this gives $H\ge s/(1+C)$, also when that $L$ vanishes.

## When the entire coefficient tail is periodic

Assume $C_\lambda\le C<\infty$, and let $B$ be any polynomial with exponent gcd one and $1<M(B)<\lambda$. For any root $\beta$ an in-field $`q`$th root would have log measure $\log M(B)/q$. The preceding bound therefore excludes all primes $q>1+C$. Put $Q=\max(2,\lceil 1+C\rceil)$ and $\theta_Q=\prod_{q\le Q,\ q\ {\rm prime}}(1-1/q)$. Every $k$ coprime to all these primes is odd and yields an irreducible substitution. The sign partner $(-1)^{\deg B}B(-T)$ is distinct, since equality would contradict the nonzero constant term or the exponent gcd. The same bounds apply to it. The pair contributes at least $2\deg(B)\theta_Q$ to the Abel mean. Thus even the degrees of **all** these polynomials are bounded by $\lfloor C/(2\theta_Q)\rfloor$.

There are consequently finitely many $B$ by the coefficient bound. For each, the allowed $k$ are periodic by the same binomial criterion. Test the finitely many possible prime-power obstructions in its root field and the extra condition for multiples of four. By (2), the Gram acceptance threshold is found by increasing $k$ until the first strict crossing for $B$. Thus beyond a computable index every coefficient is a finite sum of periodic sequences and the cap is inactive. Its Abel limit is rational. If the liminf is infinite the normalized mean tends to $+\infty$. This proves the dichotomy claimed above.

## A recurrence certificate in the sense of Wilf and Zeilberger

For this series, a polynomial-coefficient recurrence for the actual $a_N$ would suffice, regardless of its order. If the series has infinitely many nonzero terms, its radius is one since the coefficients are integers and $a_N=O(\sqrt N)$. By the Pólya–Carlson theorem, holomorphic continuation across any open arc of the unit circle implies rationality. A series satisfying a nontrivial linear differential equation with polynomial coefficients has such an arc, since its finite singularities lie among the zeros of the leading coefficient. A polynomial-coefficient linear recurrence for the sequence gives such a differential equation by summing after multiplying by powers of $z$ and clearing the initial polynomial. The case of a polynomial series already satisfies the conclusions. [Pólya–Carlson and Fatou, statements and proofs](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

For a rational series with integer coefficients and radius one, Fatou's theorem makes all poles roots of unity. Thus on each residue class modulo a common multiple of their orders the coefficients eventually agree with a polynomial in the index, by partial fractions. The sublinear cap forces each of these polynomials to be constant. Consequently the following are equivalent for this specific generating function: a finite Abel liminf, eventual periodicity, rationality, holomorphic continuation across some arc, and existence of a nontrivial polynomial-coefficient linear recurrence for its coefficients. The divergent alternative has the whole circle as a natural boundary.

Given a *proved* recurrence $\sum_{i=0}^k p_i(n)a_{n+i}=0$ for $n\ge n_0$, with rational polynomials and $p_k$ nonzero, we can find the cutoff without guessing a bound on its period. Choose $n_1\ge n_0$ beyond all integer roots of $p_k$. Enumerate candidate pairs of preperiod and positive period in increasing order of their sum. For each pair compute the needed finite prefix from (1) and extend it by the proposed periodic pattern. Check its agreement through $n_1+k$ and check the recurrence on the finite initial section. Once in the periodic part, the recurrence residual is a polynomial of degree at most $\max_i\deg p_i$ on each residue class. Testing one more than that many values in each class proves it vanishes there identically. Forward uniqueness beyond $n_1$ then certifies every remaining coefficient. Eventual periodicity guarantees termination. The average of the period is exactly $C_\lambda$, so the finite degree search follows. The unrestricted sequence currently has no proved recurrence. Matching a finite prefix checks examples only.

## An exact calibration at 59/50

For stable degree at most 55 the known census below $59/50$ gives just $B_+(T^k)$ and $B_-(T^k)$ where $B_+$ is the degree-ten polynomial of $\tau$ and $B_-(T)=B_+(-T)$. Both substitutions are irreducible for every $k$. Stable degree here means the least degree of a positive power of a root. Direct integer arithmetic at just two successive substitution indices gives

~~~math
       R_{1200}(B_+)>(59/50)^2>R_{1300}(B_+).
~~~

The ratios for the two signs agree. Therefore (2) and monotonicity give the **whole restricted generating function**, including the initial degrees,

~~~math
                  10\sum_{k=13}^{19}kz^{10k}
                           +\frac{200z^{200}}{1-z^{10}}.             \tag{4}
~~~

The first nonzero coefficient is at degree 130. At all degrees from 200 onward the coefficient is 200 on multiples of ten and zero elsewhere. Its normalized Abel limit is 20. [Census and irreducible substitutions](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Exact Gram comparisons](verify_degree_abel_mean.py)

A unit of smaller measure than $\tau$ gives the minimizing $\alpha$ above with $d\ge56$, by the same census. Its two sign families at $j=1$ are disjoint from the known families by measure. Any fixed finite union survives the cap eventually. Its additional contribution of $2d\ge112$ proves the announced bound 132. In fact if the full liminf is below 132, the sharp measure bound just proved excludes both signs of any unit of measure below $59/50$ being proper powers in its own field, since $59/50<\tau^2$. This also excludes the exceptional quartic obstruction. Any additional exponent-gcd-one polynomial under $59/50$ would therefore contribute in every substitution degree, alongside its sign partner. Its degree would be at least 56, giving the same contradiction. In this case (4) would be the full generating function.

## A version computed using only ordinary binary subset counts

In (1) one can instead test $K_{N^2}(P)<\lambda^{N^2}$, where $K_m$ counts sums of subsets of the first $m$ powers of a root. The coefficient is again finite and computable. A passing polynomial divides a nonzero difference of two binary words of length $N^2$, because $\lambda<2$. Factor the finitely many such differences and test the resulting list by polynomial remainders. For $P=B(T^k)$ irreducible, the exponent classes modulo $k$ are independent over the field of a root of $B$. Therefore

~~~math
                   K_{(dk)^2}(B(T^k))=K_{d^2 k}(B)^k .
~~~

For each fixed $B$, the embedding-box estimate gives $K_m(B)\le (6m)^d M(B)^m$. Hence every $B$ with $M(B)<\lambda$ passes for all sufficiently large admissible $k$. The same lower estimate (3), degree cutoff $\lfloor C/2\rfloor$, and sharp sufficient threshold 132 all apply to the Abel mean of this binary-count series. Its coefficients use ordinary subset sums and polynomial factorization. Formula (4) is the exact calibration for the Gram version. [Embedding-box estimate](an-abel-degree-cutoff-from-the-first-small-binary-subset-count.md)
