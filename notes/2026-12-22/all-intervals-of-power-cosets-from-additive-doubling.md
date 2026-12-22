# All intervals of power cosets from additive doubling

## One binary word

Write $X=2^n$. Let $p$ be an $n$-bit prime and $q\mid p-1$ a prime with

```math
               \sqrt n\le\ln q\le (\ln X)/1000 .
```

Write $`B_q=(\mathbb F_p^\times)^q`$. For $`x\notin B_q`$ the cosets are $`x^jB_q`$ indexed by $j\in\mathbb Z/q\mathbb Z$. At width $m$ put

```math
 Y_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad N=|Y_m|-1,\quad S=\ln N,
 \qquad G=\ln\frac{|Y_m+Y_m|}{|Y_m|}.
```

Count distinct nonzero sums. For any cyclic interval $J$ of length $R$ in the index group put

```math
        T(J)=\left|Y_m\cap\bigcup_{j\in J}x^j B_q\right|,\qquad
        B=\ln(q/R),\qquad D=S-B .
```

Here $e^D$ is the expected count under uniform distribution.

**Theorem.** Outside $O(X\exp(-(\ln n)^2))$ primes, simultaneously for all such $q,x$ with $`x\notin B_q`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$, all $1\le m\le n^2$ with $S\ge(\ln n)^6$ and $`\ln|Y_m|\le\min(m,n)(\ln2)/68`$, and all intervals, we have

```math
 \boxed{\begin{gathered}
   D\ge C\left(\frac{S}{\ln(2+S)}+G\right)+1000\,SB/n
   \quad\Longrightarrow\quad
        \left|e^{-D}T(J)-1\right|\le \exp(-cD^2/S).
 \end{gathered}}                                                     \tag{1}
```

Below we give a version without the small-rate cutoff for reductions from a prescribed family, including the [application with a single short binary collision](an-abel-average-predicts-the-last-power-coset.md#which-units-can-occur). Constants $C,c>0$ are absolute.

For instance, along sequences in the theorem with $m=n$, $S=o(n)$, the logarithm of the largest cyclic spacing between successive occupied exponents is

```math
                     (\ln q-S)_++o(S).                              \tag{2}
```

In particular every coset is occupied when $\ln q\le (1-\epsilon)S$ for any fixed $\epsilon>0$ and all sufficiently large $n$. The singleton assertion holds even if $`x\in B_q`$, in which case one counts each coset directly. The interval assertion for $`x\notin B_q`$ allows choosing the interval after seeing every sum. The [second moment alone](the-threshold-for-hitting-a-prescribed-power-coset.md#all-intervals-and-the-first-hit) requires about twice the logarithmic size for this conclusion.

Two facts make (1) possible. Additive doubling controls a multiplicative relation on four entries of a long tuple. Also, every Fourier term in a centered moment needs a splitting test on just two elements of a number field, irrespective of the order of the moment.

## A version for families of lifts

Take a list of nontorsion algebraic units $\alpha$ of degrees $d\le n$ and log Mahler measures $H\le \ln(2n)$, with costs $W=W(\alpha)$ satisfying

```math
     W\ge 10(\ln n)^2,\qquad \max W=o(n),\qquad
                         \sum_{\alpha} e^{-W}\le1 .
```

For a degree-one reduction $`x\notin B_q`$ of any listed unit consider the same widths, now $1\le m\le n^2$ with $(\ln n)^6\le S\le(\ln X)/10$ and no condition on the order. Use the native nonzero set $`A=Y_m(\alpha)\setminus\{0\}`$. For the eligible widths it has size $N$ after the prime deletions below. Define

```math
 E_\times(A)=\#\{(a,b,c,d')\in A^4:ab=cd'\},\qquad
                          L=\ln(E_\times(A)/N^2).
```

**Family estimate.** The conclusion of (1) holds under the condition

```math
 \boxed{\displaystyle
        D\ge C\big(W+L+(S^2\ln n)^{1/3}\big)+1000\,SB/n .}           \tag{3}
```

For $R=1$ the estimates apply to every coset even when $`x\in B_q`$, with an arbitrary numbering. The same exceptional set works for all listed reductions. In (3) one can always replace $L$ by $2G+O(\ln n)$. There is a separate sufficient condition $S\ge 2B+C W$ for an individual coset ($R=1$), with relative error $O(e^{-W})$ simultaneously for all cosets. If $W=o(\sqrt n)$ uniformly we can also discard all primes where any listed reduction lies in $`B_q`$.

To pass to (1), take all units of degree at most $n$ and $H\le1$. By the [bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) one can take $`W=C_0(d/\ln(2+d)+(\ln n)^2)`$ for a suitable constant. The [one-in-sixty-eight lift](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) at width $\min(m,n)$ gives such a unit with $`0.38d\le\ln|Y_m|\le S+1`$. Its reduction has residue degree one after removing prime divisors of the minimal polynomial discriminants. These discriminants have log absolute values $O(n\ln n)$ by Hadamard, so the cost is $X^{o(1)}$ primes. The two terms $W$ and $(S^2\ln n)^{1/3}$ are $O(S/\ln(2+S))$ in the indicated range.

For (2), the [fixed digit estimate (5)](one-palindromic-collision-without-a-prefix-test.md#counting-the-candidates-by-shorter-words) at the native lift gives $G=o(S)$, since $`2\ln|Y_n|-\ln|Y_{2n}|\le\ln|Y_n|`$. Reduction preserves the sets used here as shown below. For fixed $\epsilon>0$ take $R=\lceil q\exp(-(1-\epsilon)S)\rceil$. Then $B\le(1-\epsilon)S$ and $SB/n=o(S)$, so every such interval contains a hit. The largest spacing is at least $\max(1,q/N)$ by counting. Letting $\epsilon$ decrease proves (2), with spacing $q$ for a single occupied exponent.

## Reduction and multiplicative energy

Delete primes dividing the discriminants as above. For each candidate and width select up to $\lfloor X^{1/10}\rfloor+2$ different native readings, all if possible. Delete prime divisors of norms of their nonzero differences. If the native count exceeds $X^{1/10}+1$, this selection alone forces the reduced count to exceed $X^{1/10}+1$. The full native set then reduces bijectively at the widths in question. For native sizes at most $X^{1/10}+1$ do the same for all differences between members of $`Y_m(\alpha)+Y_m(\alpha)`$. Each log absolute norm is at most $mH+d\ln(4m)$ by evaluation at the embeddings. All deletions together cost at most $X^{2/5+o(1)}$ primes.

Here is a direct proof of the energy bound using sectors and nearest neighbors. For the complex sum-product method see [Konyagin and Rudnev, Section 2](https://arxiv.org/pdf/1207.6785#page=3). For any finite set $A\subset\mathbb C^\times$,

```math
                    E_\times(A)\ll |A+A|^2\ln(2|A|).                 \tag{4}
```

Count ordered pairs $(a,b)\in A^2$ by slope $b/a$. The sum of squared counts is the energy. Partition the denominators $a$ into eight angular sectors and use Cauchy–Schwarz to handle the sectors separately. In one sector group slopes of multiplicity between $h$ and $2h$ dyadically. If there is just one slope, $`h^2\le |A|^2`$. Otherwise assign each slope $\lambda$ a nearest other slope $\mu$ in its group. For every pair of representations $(a,b),(c,d')$ at $\lambda,\mu$ form $(a+c,b+d')$. For fixed $\lambda$ these sums are distinct by inversion of the two linear equations. Their slopes $z$ satisfy

```math
         |z-\lambda|=|c/(a+c)|\,|\mu-\lambda|<|\mu-\lambda|.
```

The strict inequality uses the common sector of the two denominators. These open nearest-neighbor disks have bounded overlap. At a point in two disks the two directions to their centers make an angle greater than $60$ degrees, since the distance between the centers exceeds both distances to the point. A center belongs to no other disk. Thus each group contributes $`O(|A+A|^2)`$ to the energy, proving (4). Applying it in a complex embedding gives the stated bound on $L$.

## Counting the tuples that survive centering

Work in $F=\mathbb Q(\alpha)$ and take ranks in $F^\times$ modulo torsion, tensored with the rationals. For a list from $A$ let $t$ denote its rank **modulo the line of $\alpha$**, so that adjoining $\alpha$ gives rank $t+1$. We use even $r\le O(n^{1/3})$. The number of ordered $r$-tuples of rank $t$ is at most

```math
             \exp(tS+O(r^2\ln n)).
```

If $t>2r/3$ and deletion of any entry preserves the rank, this improves to

```math
             \boxed{\exp((t-1)S+L+O(r^2\ln n)).}                     \tag{5}
```

For the first bound choose basis positions and their values freely. Each remaining position has at most $\exp(O(r\ln n))$ choices by height packing. Indeed the [height argument for two entries](the-threshold-for-hitting-a-prescribed-power-coset.md#a-second-moment-for-prescribed-labels) works in any rank $v$. For a finite sample in the span, embed using the weighted logarithms at all relevant places, with norm equal to the absolute logarithmic height by the product formula. The real dimension is at most $v$, and the separation between distinct images is $\gg1/(d\ln^3(2d))$ by the height bound for nontorsion elements. There are at most $2d^2$ roots of unity. Hence the number with height at most $U\ge1$ is at most $`2d^2(C_1 U n^3)^v`$. Here the heights of the entries and $\alpha$ are $O(n^3)$.

For the second bound choose a basis again. Express each other entry in it, working modulo the line. Each expression and its nonzero basis terms form a minimal dependent sublist, called a circuit. Their union contains all basis positions, since an omitted position would lower the rank upon deletion. If every circuit had at most three positions, $t\le 2(r-t)$. Thus there is a circuit of size $k\ge4$.

For that circuit there is a relation

```math
                  \prod_{i=1}^k u_i^{a_i}=\zeta\alpha^b,
 \qquad a_i\ne0,\quad \max(|b|,|a_1|,\ldots,|a_k|)
                          \le\exp(O(r\ln n))
```

with $\zeta$ a root of unity in $F$. Indeed the $k$ elements together with $\alpha$ have rank $k$. Take products with exponents from $0$ to $P$ on the $k+1$ entries. The height is $O((k+1)Pn^3)$, so for $`P=\lceil n^{C_2(k+1)}\rceil`$ the packing bound is less than $(P+1)^{k+1}$ for large enough $`C_2`$. Subtract two exponent vectors giving the same image modulo torsion. Minimality and the infinite order of $\alpha$ force all $`a_i\ne0`$.

There are $\exp(O(r^2\ln n))$ choices of relation and positions. Fix $k-4$ circuit entries. For nonzero integers $a,b'$ the squared $\ell^2$ norm of the representation count of $u^a v^{b'}$ on $A^2$ is at most $`2d^2 E_\times(A)`$. Indeed this square counts equalities between two powered ratios. Each power map has fibers of size at most $2d^2$ in $F^\times$, so pushing the ordinary ratio counts forward multiplies their squared norm by at most $2d^2$. Apply Cauchy–Schwarz. Pair the last four positions and apply Cauchy–Schwarz again, allowing multiplication by a fixed constant and inversion. They have at most $`2d^2 E_\times(A)`$ choices in total.

The circuit has rank $k-1$ modulo $\alpha$, so choose another $t-k+1$ free entries and apply packing to the rest. This gives (5), since $N^{k-4} N^2 N^{t-k+1}=N^{t-1}$.

## Only two splitting tests per Fourier term

Sample degree-one places of $`F(\mu_q)`$ of rational prime norm in $(X/2,X]$ uniformly after the deletions. Condition on $\alpha$ reducing outside $`B_q`$, and write $\chi$ for the unique homomorphism from the residue multiplicative group to the additive group $`\mathbb F_q`$ with $\chi(x)=1$. In the model, use a uniform linear functional on the span of the classes of $`\alpha,u_1,\ldots,u_r`$ in $F^\times/(F^\times)^q$ subject to the value one at $\alpha$.

The rank of every sublist together with $\alpha$ agrees over the two fields of scalars. To see this, for an independent list of length $v\le r+1$ a nonzero dependence modulo $`q`$th powers would give one with coefficients of size $O(q^{1-1/v})$. Subtract two of the $q$ multiples of the dependence in the same box after partitioning each coordinate into $\lfloor(q/2)^{1/v}\rfloor$ intervals. A root in $F$ of the resulting product would have positive height $O(v n^3 q^{-1/v})$, contradicting the separation above since $\ln q\ge\sqrt n$. In the other direction use a primitive integral relation modulo torsion. Every root of unity in $F$ is a $`q`$th power there since $q>2d^2$.

For $`a_i\in\{0,\ldots,q-1\}`$ put $`v=\prod_i u_i^{a_i}`$. The Fourier mode of interest is $\exp(2\pi i\chi(v)/q)$. If the class of $v$ belongs to the span of $\alpha$ modulo $`q`$th powers, its label is deterministic and agrees with the model. Otherwise for each $j$ the conditional probability that $\chi(v)=j$ is

```math
                       q^{-1}(1+O(X^{-1/50})).                      \tag{6}
```

Indeed before conditioning test $v\alpha^{-j}$ for being a $`q`$th power, subtract the simultaneous test with $\alpha$, then divide by the probability that $\alpha$ is a nonpower. The three probabilities used are respectively $q^{-1},q^{-2},1-q^{-1}$ up to relative errors $O(X^{-1/50})$.

For clarity, adjoining the indicated radicals over $`F(\mu_q)`$ has degree $q$ or $q^2$ by independence and the [radical degree argument](quotients-of-the-collision-exponents-at-one-prime.md#the-law-for-several-multiplicative-labels). Passing from $F$ to $`F(\mu_q)`$ preserves independence by the norm, since its degree divides $q-1$. At the sampled places the radicands are units and the residue characteristic differs from $q$, so complete splitting is equivalent to the tests by lifting simple roots. The degree upstairs is at most $d q^3$. All radicands are integral, using that $\alpha$ is a unit, and their log positive sizes at every embedding are $O((r+1)qn^3)$. The tower formula with the polynomial discriminants of $T^q-1$ and $T^q-w$ for each radicand $w$ bounds the log discriminant by $`d q^3\,O((r+1)q^2 n^4)`$. Thus degree and log discriminant are below $X^{1/150}$. The [prime ideal estimate (1)](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md), using [Cureton and Thorner, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2#page=3), applies in both fields. Previous deletions remove at most $X^{2/5+3/1000+o(1)}$ places in either. Dividing the count upstairs by the relative degree and by the sample size proves the probabilities.

It follows that the expectation of **each** Fourier mode differs from the model by $O(X^{-1/50})$. For $`f_J=1_J-R/q`$ the sum of absolute normalized Fourier coefficients is $O(\ln q)$ by the geometric series bound $1/(2\min(a,q-a))$ at frequency $`0<a<q`$. Thus the error in the expectation of $`\prod_{i=1}^r f_J(\chi(u_i))`$ is at most

```math
                         X^{-1/50}(C_3\ln q)^r .                    \tag{7}
```

In particular there is no factor $q^r$ in (7).

## The centered moment and the moving interval

Set $Z=T(J)-e^D$. For the model, a tuple with an entry independent of all others modulo the line of $\alpha$ contributes zero, because its label is independently uniform. For rank $t$ the absolute expectation of the product is at most $2^r e^{-tB}$. In the expansion, any selected set of indicators of rank $t'$ has expectation at most $e^{-t'B}$ by choosing a basis. The number of omitted indicators is at least $t-t'$ and each supplies $e^{-B}$.

Combine this with (5) and (7). Since $t\le r-1$ for surviving tuples, for any even $r$ in range,

```math
 \mathbb E |Z|^r\le
 e^{O(r^2\ln n)}
 \left(e^{2rD/3}+e^{-S+L+(r-1)D}\right)
             +X^{-1/50}(C_3 N\ln q)^r                               \tag{8}
```

when $D\ge0$. In particular the second term in parentheses, divided by $e^{rD}$ and multiplied by $q/R$, is $e^{L-2D}$. The extra factor $e^{-S+L}$ from four circuit entries pays for moving the interval.

Here are details to keep the errors uniform. Group lengths by $`R_0\le R<2R_0`$ for dyadic $`R_0`$ and let $`B_0=\ln(q/R_0)`$, $`D_0=S-B_0`$. Use only scales where (3) holds for at least one length. Take

```math
              r=2\lceil 3S/D_0\rceil,\qquad
                     \delta=\exp(-D_0/(1000r)).
```

We have $`D_0=D+O(1)`$, $`6S\le rD_0\le8S`$, $r\ll n^{1/3}$ and $`r B_0\le0.008n+O(r)`$ by (3). The constant in (3) can ensure that $L$, $W$ and the entire $O(r^2\ln n)$ in (8) are each at most $`D_0/100`$.

Round both ends of each interval inwards and outwards on a grid of spacing $`\max(1,\lfloor\delta R_0\rfloor)`$ with a possible shorter final spacing. Use the full circle if the outer interval covers it. With spacing one use exact intervals. There are $`O(e^{B_0}\delta^{-2})`$ resulting intervals by counting possible starts and endpoints within $`3R_0`$ of a start. The lengths change by $`O(\delta R_0)`$, so the new log expectation is $`D_0+O(1)`$.

Apply Markov's inequality at relative error $\delta$ on each grid interval. After this union the logs of the first two bounds from (8) are at most

```math
 \begin{aligned}
  &B_0-rD_0/3+(r+2)\ln(1/\delta)+O(r^2\ln n),
  \\ &-2D_0+L+(r+2)\ln(1/\delta)+O(r^2\ln n).
 \end{aligned}
```

Both are below $`-D_0/2`$. The last error has log at most

```math
     -(\ln X)/50 + B_0+r B_0+(r+2)\ln(1/\delta)+O(r\ln n)
                            \le -0.003n
```

for large $n$, using $`B_0\le(\ln X)/1000`$ and $`D_0\le(\ln X)/10`$. Inclusion now gives relative error $O(\delta)$ on the original interval, implying the conclusion of (1) with an absolute $c>0$.

For the separate assertion on singletons take $r=2$. Only ranks zero and one survive, so the sharper direct bound is $`n^{O(1)} e^D+O(X^{-1/50}(C_3 N\ln q)^2)`$ by packing. A union over $q$ classes at relative error $e^{-W}$ gives the desired saving when $S\ge2\ln q+C W$.

A conditional failure probability $P$ costs at most $O(XdP/(nq))$ rational primes. Each relevant degree-one place of $F$ splits into $`[F(\mu_q):F]\ge(q-1)/d`$ sampled places with the same outcome. For the exceptional event $`\alpha\in B_q`$ before conditioning, use $P=O(1/q)$, summable over the lists if $\max W=o(\sqrt n)$. For all other failures we have $P\ll e^{-3W}+e^{-0.003n}$ by increasing $C$. Sum over the polynomial number of scales and widths, over $q$ using $\sum 1/q\ll n$, and over the lists using $\sum e^{-W}\le1$. This proves the family estimate and (1) when $`x\notin B_q`$.

## Singletons without an index generator

To count every individual coset, omit the conditioning and choose a uniformly random nonzero homomorphism $\chi$ independently at each sampled place. Use ordinary multiplicative rank modulo torsion throughout, without adjoining $\alpha$. The tuple proof is unchanged, with the factor $\alpha^b$ absent from the circuit equation. A Fourier product $v$ of trivial class modulo $`q`$th powers has deterministic label zero, as in the uniform linear model. For a nontrivial class the single radical test gives probability $q^{-1}(1+O(X^{-1/50}))$ at zero, and the other labels share the remaining mass equally by random scaling. This proves (7) again. The event of failure at **some** singleton is independent of the chosen scaling. Hence the same union bounds apply to all $x$, even those in $`B_q`$.
