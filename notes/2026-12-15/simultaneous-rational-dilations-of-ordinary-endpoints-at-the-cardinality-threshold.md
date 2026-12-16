# Simultaneous rational dilations of ordinary endpoints at the cardinality threshold

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $S$ be the set of sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Put $Y=|S|$, $r=\lfloor\sqrt n\rfloor$, and take the first $r$ rational primes $\ell_1,\ldots,\ell_r$. For an integer vector $v$ set
~~~math
 b(v)=\prod_{j=1}^r\ell_j^{n v_j}\pmod p,\qquad
 D_T=[0,T]^r\cap\mathbb Z^r,\qquad M=(T+1)^r.
~~~
Vectors are distinct labels even when their reductions could agree. We use all $T$ with $M\le p^2$. A single constant $C>0$ suffices in the following assertions on a set of primes of relative density one. Write $L=\exp(Cn/\log n)$.

* At every $x$ of order at least $n$, if $M Y^2\le p/L$, the map $(v,z)\mapsto b(v)z$ is injective on $D_T\times (S\setminus\{0\})$. If $M Y^{2\log_2 3}\le p/L$, **any two** distinct labeled dilates of $S$ have at most one common point after arbitrary separate additive translations.
* If the order is at least $n$ and $Y\le\sqrt p/L$, sample $V$ uniformly from $D_T$ and independently choose $U$ uniformly among the distinct nonzero endpoints, or by independent fair bits conditional on a nonzero endpoint. For a random variable $Z$ let $\operatorname{Col}(Z)=\Pr(Z=Z')$ for an independent copy. Then simultaneously for every such $T$,
~~~math
 0\le\operatorname{Col}(b(V)U)-\frac{\operatorname{Col}(U)}M
       \le \frac Lp .                                                   \tag{1}
~~~
  In particular the union of the $M$ dilates contains at least $[1/(M(Y-1))+L/p]^{-1}$ distinct nonzero residues. It has size $(1-o(1))M(Y-1)$ whenever $LM(Y-1)/p\to0$. For $Y=p^{o(1)}$ one can take $M=p^{1-o(1)}$ already in the exact disjointness statement: the largest admissible $T$ loses only a factor $\exp(O(\sqrt n))$ by rounding.
* At each width prescribe any nonempty list of $W$ binary words, the same for all primes in that dyad. At **every** nonzero $x$ and every $T$, an equality $b(v)U(x)=b(w)V(x)\ne0$ for words from the list and distinct labels in $D_T$ implies
~~~math
                     Y\ge\frac{p}{M W^2\exp(C\sqrt n)} .                \tag{2}
~~~
  Here the density-one set can depend on the sequence of lists. In particular the lists of single powers, or of all words with at most a fixed number of occupied sites, give $Y\ge p^{1-\delta-o(1)}$ from one such equality at $M\le p^\delta$. The sparse-word test has no cutoff on the order.

## Separating the dilations over the integers

Any complex root $\alpha$ of a nonzero binary word difference, after removing its initial monomial and choosing its leading sign, is an algebraic unit. Every conjugate has absolute value strictly below two by the geometric series bound. Each native endpoint $u$ and every difference of two endpoints consequently has absolute value below $2^n$ at each embedding. For $d=\deg\alpha$ a nonzero such value has integral norm of absolute value below $2^{nd}$. In particular it is never divisible by $\ell_j^n$ in the ring of integers.

For $h\ne0$ write $b(h)=A/B$ over the rationals with positive coprime numerator and denominator. At least one of $A,B$ is divisible by an entire $\ell_j^n$. Therefore for nonzero native endpoint values $u,v$ the algebraic integer $Au-Bv$ is nonzero: equality and the integer Bézout identity would force the opposite endpoint to be divisible by that prime power. The same holds for nonzero endpoint differences. If $\|h\|_\infty\le T$, then $\log(AB)\le n r T\log\ell_r$. Throughout the parameter range $T\le\exp(O(\sqrt n))$. The elementary bound $\log\ell_r=O(r)$ from Bertrand's postulate is enough. Hence for $d\le n$ the logarithm of the absolute norm of each such nonzero test is at most $\exp(O(\sqrt n))$. There are at most $(2T+1)^r\le 2^r M$ possible differences of exponent labels, and at most $\exp(O(\sqrt n))$ choices of $T$.

## A single exceptional-prime estimate for all endpoint values

Take $X=2^{n-1}$ and $X<p<2X$. We use the established dyadic endpoint sieve. There are at most $\exp(C_0 n/\log n)$ catalogue polynomials of degrees at most $n$ and bounded Mahler measure. On density-one primes every eligible mark with $Y\le\sqrt p/L$ has a catalogue label. For cutoffs $B_0\le\sqrt X\exp(-C_1 n/\log n)$ one can require each labelled mark with $Y\le B_0$ to have a bijective native endpoint lift: at the first width where native size exceeds $B_0$, or at full width, there are at most $2B_0$ endpoints. Excluding prime divisors of their nonzero difference norms costs $O(B_0^2 n^{O(1)})$ in total logarithm per label, since the labels have bounded measure. An injective reduction at the stopped width prevents an early crossing. The bijection preserves word multiplicities. In particular a noncrossing label of such size divides a nonzero signed difference at full width, as needed for the separation argument. [Catalogue and endpoint sieve](a-fixed-integer-dilation-separates-the-ordinary-cyclic-subset-sums.md#separation-over-the-integers)

Use cutoffs $B_0=(X\exp(-C_2 n/\log n)/M)^{1/2}$ separately at each $T$, with a larger $C_2$ than required above, ignoring cutoffs below one. Each noncrossing label contributes at most $B_0^2 (2T+1)^r$ nonzero difference norms from the tests $Au-Bv$ on nonzero native endpoints. Exclude their prime divisors. The bounds on norm sizes, labels and choices of $T$ make the total logarithm $o(X)$ for sufficiently large $C_2$. Summing over dyads gives the first injectivity statement after enlarging $C$. For arbitrary translations, two distinct common points would give a nonzero equality on two endpoint differences. One has $|E-E|\le |E|^{\log_2 3}$ for the native binary set $E$, by the sharp binary-to-ternary digit comparison. Use the cutoff with exponent $1/(2\log_2 3)$ and replace $B_0^2$ in the count of tests by $B_0^{2\log_2 3}$. [Digit comparison for difference sets](a-fixed-integer-dilation-separates-the-ordinary-cyclic-subset-sums.md#counting-a-single-collision)

For (1) the native lift at the single square-root cutoff suffices. For each noncrossing source, sample $u,v$ independently from either specified nonzero native law before selecting any reduction. For every $h\ne0$, the sum over dyadic primes of $\log p$ times the probability that $p$ divides $N(Au-Bv)$ is bounded by $\exp(O(\sqrt n))$. For independent uniform labels, the total weights of all **unequal** label pairs sum to at most one. Averaging the last norm bounds with these weights thus gives the same bound, with no factor $M$. Markov's inequality, summing over the catalogue, both laws and all $T$, makes the exceptional-prime count $o(X/\log X)$ at threshold $\exp(C_3 n/\log n)/X$ for sufficiently large $C_3$. For equal labels the contribution is exactly $\operatorname{Col}(U)/M$. This proves (1).

## The sparse-word estimate without a catalogue

Take two independent fair binary words at width $n$ and condition their polynomial difference $D$ on being nonzero. Strip its initial power and choose its leading sign. A constant difference is permissible and supplies no roots. For each prescribed pair of words $U,V$ and each $h\ne0$ in the difference box let $Q=A U-B V$. Zero words can be omitted. The polynomial $Q$ is nonzero since $A,B$ are distinct coprime positive integers and the nonzero coefficients in each word are one.

Remove from $D$ the full multiplicities of all its irreducible factors dividing $Q$, to get $D_0$. Each removed factor divides both $U$ and $V$: at any one of its roots the native separation above precludes equality of two nonzero endpoints, and if one vanishes then both do. Consequently any nonzero mark with $D(x)=Q(x)=0$ and $U(x)V(x)\ne0$ modulo $p$ gives $D_0(x)=0$. It makes $p$ divide the nonzero integer $\operatorname{Res}(D_0,Q)$. Its log absolute value is at most $\exp(O(\sqrt n))$ by multiplying the bounds on $Q$ over the at most $n$ roots of the monic $D_0$.

For each fixed $T$, sum these logs over $U,V,h$ and average over $D$. The bound is $MW^2\exp(O(\sqrt n))$. At a prime admitting a witness mark choose one with largest conditional binary collision probability among witness marks. Its conditional probability is bounded by the probability that one of the resultants is divisible by $p$. Therefore, off $o(X/\log X)$ primes simultaneously for all $T$, the conditional collision probability at every witness is at most $MW^2\exp(C_4\sqrt n)/X$. Indeed Markov's inequality in logarithmic prime weight absorbs even the $\exp(O(\sqrt n))$ choices of $T$ by increasing $C_4$. Restoring the identical-word probability costs $2^{-n}$. Cauchy–Schwarz gives $1/Y$ as a lower bound on the unconditioned collision probability, proving (2).

## The positive joint spectral measure

Let the $r$ commuting unitary operators on $\ell^2(\mathbb F_p^\times)$ permute residues by multiplication by $\ell_j^n$. Start with any unit vector supported on the nonzero endpoints. Its joint spectral measure on the $r$-torus is a probability. Under the first size condition every nonconstant Fourier moment with $\|h\|_\infty\le T$ vanishes exactly. Each such $h$ is a difference of two labels, and the corresponding translates of the initial vector have disjoint supports. In particular the squared norm of any analytic polynomial in the operators of coordinate degrees at most $T$, applied to the vector, is exactly the sum of the squared absolute coefficients. This realizes Haar moments with the actual nonzero endpoints even for multipliers whose ordinary binary growth might be subexponential. A failure of this identity for a single polynomial gives the first positive lower bound for $Y$ above. The existence of a failure at a budget $M\le p^{1-\epsilon}$ for every eligible slow mark remains open.

## Spectral mass at both edges for the two dilations 2 and 3

Use just two commuting operators $U,V$ on $\ell^2(\mathbb F_p^\times)$, given by dilation by $2^n,3^n$. Let $P=(U+U^{-1}+V+V^{-1})/4$, and let $\mu$ be its spectral measure at **any** unit vector supported on the nonzero ordinary endpoints. Thus $\mu$ counts eigenvalues with the squared projection weights of that vector. On a density-one prime set, along every sequence of eligible marks with $Y\le p^\beta$ for fixed $0<\beta<1/2$, and every $\eta=p^{-a+o(1)}$ with $0<a<2(1-2\beta)/3$, one has
~~~math
              \mu([1-\eta,1])\sim\frac{\eta}{\pi},
              \qquad \mu([-1,-1+\eta])\sim\frac{\eta}{\pi}.             \tag{3}
~~~
The asymptotics are uniform in the initial vector. In particular, if the relative error at either edge stays bounded away from zero along a sequence at a fixed exponent $0<a<2/3$, then the original binary sums along that sequence satisfy
~~~math
               \liminf\frac{\log Y}{\log p}\ \ge\ \frac12-\frac{3a}{4}.
~~~
The estimates address nonzero support vectors, including the square root of the fair endpoint law conditional on nonzero. This measure is generally different from unweighted eigenvalue counting.

To see the angular resolution for two generators, repeat the injectivity sieve with $r=2$. There are $O(T^2)$ ratio vectors up to height $T$ and each norm has logarithm $O(n^{O(1)}T)$. Use only dyadic $T$ and take the corresponding support cutoff $B_0=(X\exp(-C_5 n/\log n)/T^3)^{1/2}$. The stopping and norm exclusions give exact agreement with Haar on the two-torus for all joint Fourier moments of sup norm at most $T$ whenever $T^3Y^2\le p/L$, after enlarging $C$. Rounding $T$ up to a power of two changes this cutoff by only a constant factor, absorbed in $L$. This prime set and cutoff work independently of $\beta,a$.

For $Q_\pm=(1\pm P)/2$, the $k$th power expands in the two commuting dilations. The sum of absolute coefficients outside the box is bounded by the escape probability of a lazy square-lattice walk after $k$ steps: each coordinate increment is bounded by one and centered, so it is at most $4\exp(-T^2/(2k))$ by the elementary exponential-moment bound. This also bounds the negative-sign expansion, whose unsigned coefficients are dominated by the positive one. The difference of the actual and Haar $k$th moments of $Q_\pm$ is at most twice this tail. On the torus, $P$ is $(\cos\theta_1+\cos\theta_2)/2$ for angles uniform on $[-\pi,\pi]^2$. The Haar $k$th moments of either $Q_\pm$ are asymptotic to $2/(\pi k)$. For the positive sign its unique maximum is at the origin, where $Q_+=1-(\theta_1^2+\theta_2^2)/8+O(|\theta|^4)$. Rescale by $\sqrt k$ and integrate the limiting Gaussian against $d\theta/(2\pi)^2$, bounding the integral away from the origin exponentially and using Gaussian domination near zero. Translation of both angles by $\pi$ gives the other sign.

Take $T$ of order $(p/(LY^2))^{1/3}$, rounding down. The hypotheses give $T^2\eta/\log(1/\eta)\to\infty$. Thus for every fixed $s>0$, at $k=\lfloor s/\eta\rfloor$ the tail is $o(\eta)$, and the actual $k$th moment is $(2/(\pi s)+o(1))\eta$. Boundedness of the spectral variable in $[0,1]$ allows noninteger powers by sandwiching between consecutive integers. For the positive edge set $w=((1+\lambda)/2)^{1/\eta}$ and give its image the weighted measure $\eta^{-1}w\,d\mu$. For every integer $j\ge0$ its $j$th moment tends to $2/(\pi(j+1))$. Polynomial approximation on $[0,1]$ gives weak convergence to $2\,dw/\pi$. The target interval is $w\ge (1-\eta/2)^{1/\eta}\to e^{-1/2}$. Integrating $w^{-1}$ over that interval against the weighted measure yields the limit $(2/\pi)\int_{e^{-1/2}}^1 dw/w=1/\pi$. Replacing $\lambda$ by $-\lambda$ proves the second limit. This proves (3) and its contrapositive.

For vectors supported on the values of a prescribed list the stronger exponent from (2) also passes to the spectral edges. Suppose the lists have $W\le p^{\omega+o(1)}$ and $Y\le p^\beta$ with $\beta+2\omega<1$. Then (3) holds for every
~~~math
                       0<a<\frac{2(1-\beta-2\omega)}3 ,
~~~
at **all** nonzero multipliers, for every unit vector supported on the nonzero values of the list. Indeed apply the sparse-word resultant argument with $r=2$ and dyadic $T$. Its total log-prime weight before the Markov step is $O(W^2 T^3 n^{O(1)})$ per $T$, since each of the $O(T^2)$ tests per word pair costs $O(T n^{O(1)})$. There are $O(n)$ relevant dyadic $T\le p$, so on density-one primes the existence of any witness gives $Y\ge p/(W^2 T^3 n^{C_6})$ for an absolute $C_6$, using the same conditioning and restoring the diagonal as in (2). If $Y\le p^\beta$ one can therefore choose $T=p^{(1-\beta-2\omega)/3-o(1)}$ with no witness, and the preceding proof applies. In particular for a unit vector on the **original powers** $1,x,\ldots,x^{n-1}$, a relative discrepancy bounded away from zero at either edge forces
~~~math
                   \liminf \frac{\log Y}{\log p}\ge 1-\frac32 a .
~~~
This gives the exponent $1/2$ from a failure at angular spectral width $p^{-1/3}$. For lists with at most $j$ selected binary sites, where $j$ is any fixed integer, the same bound holds since $W\le n^{O(j)}$.

## A single collision criterion and a calibrated decoding threshold

For $0<a<1/2$ choose $T=\lfloor p^{(1-a)/r}\rfloor-1$, so $M\le p^{1-a}$ and $M=p^{1-a+o(1)}$. The following finite-field assertion is equivalent to the ordinary exponential-growth conjecture: **for some such $a$, on a density-one set of primes, every multiplier of order at least $n$ admits two distinct exponent labels in $D_T$ and two ordinary binary words with nonzero endpoints whose labeled dilates agree.** Only one equality of residues is required. Indeed, uniform exponential growth gives $Y\ge p^\delta$ for a fixed $\delta>0$. Take $a<\min(1/2,\delta)$; there are more labeled nonzero endpoints than nonzero field residues for all large $p$. Conversely even a single such equality implies $M Y^2>p/L$ on the density-one prime set above, hence $Y\ge p^{a/2-o(1)}$. The test can also be read as asking whether one nonconstant joint Fourier moment of the normalized nonzero-endpoint indicator is strictly positive in the difference box. This criterion leaves open the existence of a fixed $a$ for all the eligible multipliers.

There is a sharper threshold if a fixed fraction of labels are ambiguous. Choose the label and the distinct nonzero endpoint independently and uniformly. The optimal probability of recovering the label from their product equals $|b(D_T)(S\setminus\{0\})|/[M(Y-1)]$. Indeed each label gives at most one endpoint at each output, and all input pairs are equiprobable. Let $M_*$ be the smallest tested budget $M$ at which this probability is at most $1/2$. At each slow mark $Y\le\sqrt p/L$,
~~~math
       \frac{p}{L(Y-1)}\ \le\ M_*\ \le              \frac{2p}{Y-1}\exp(O(\sqrt n)).
~~~
The lower bound follows from (1) by Cauchy–Schwarz. For the upper bound take the next allowed $r$th power at least $2p/(Y-1)$; consecutive allowed sizes have ratio at most $2^r$, and this choice lies below $p^2$ for large $p$. Thus $\log_p M_*=1-\log_p(Y-1)+O(1/\log\log p)$ uniformly throughout the stated range.
