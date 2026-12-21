# Primitive root readings from independent units

Write $X=2^n$, let $\pi_n$ count primes in $(X/2,X]$, and put

~~~math
 S_m(x)=\left\{\sum_{i=0}^{m-1}e_i x^i:e_i\in\{0,1\}\right\}.
~~~

The growth assertion is that some $\delta>0$ gives $\ln|S_n(x)|\ge\delta n$ for every sufficiently large $n$, every prime $p$ in this interval and all $x\in\mathbb F_p^\times$ of order at least $n$.

**Primitive root criterion.** The growth assertion is equivalent to the following condition. For some fixed integer $k\ge2$, at arbitrarily large $n$, all but $o(\pi_n)$ of the primes in the interval satisfy

~~~math
 \#\left\{g\text{ primitive modulo }p:
          |S_{kn}(g)|=|S_n(g^k)|^k\right\}=o(n).                       \tag{1}
~~~

The inner error is uniform over the retained primes. In particular it suffices to prove strict inequality for every primitive root on a density-one set of primes. One may require $k$ to be a power of two.

The equality means that the sum of the $k$ sets $g^a S_n(g^k)$ for $0\le a<k$ is direct. Strict inequality asks for just one signed relation $\sum_{i<kn}c_i g^i=0$, $`c_i\in\{-1,0,1\}`$, with a nonzero subsum on some residue class modulo $k$. Under growth, any fixed $k$ with $k\delta>\ln 2$ works. Indeed $`\mathop{\mathrm{ord}}_p(g^k)\ge(p-1)/k\ge n`$ eventually and $|S_n(g^k)|^k>p$.

**Quantitative converse.** Suppose growth fails. Fix any $k\ge2$, $\delta>0$, integer $J\ge1$ and $0<\tau<1/(J+1)$. At every sufficiently large $n$ there are at least $c_1\pi_n$ primes in the interval each admitting $J$ disjoint families of primitive roots of size at least $c_2 n$ each. Every member $g$ satisfies the equality in (1) and $\ln|S_n(g)|<\delta n$. Its least degree of a nonzero signed relation lies in $[c_3 n,n/2]$. For every choice of one member $g_i$ from each family,

~~~math
   \prod_{i=1}^J g_i^{v_i}\ne1\qquad
   \left(v\in\mathbb Z^J,\quad 0<\|v\|_\infty\le p^\tau\right).         \tag{2}
~~~

The constants $c_1,c_2,c_3$ are positive and may depend on the fixed parameters. We can additionally require the primes to split completely in any prescribed fixed number field. In particular one can restrict (1) to those primes, still allowing $o(\pi_n)$ exceptions. The converse also proves that testing the growth bound itself only on primitive roots suffices with the same two exceptional counts as in (1).

**Two restrictions on the test.** One can impose both of the following at once.

* Fix $0<A<B<1$. Take $k\ge68$ and count only the primitive roots in (1) for which $p^A<|S_{kn}(g)|<p^B$. Failure of growth still gives the same families with this window in place of $\ln|S_n(g)|<\delta n$. Thus one can test an arbitrarily narrow fixed range just below exponent one.
* Instead of counting exceptions, for each primitive $h$ ask for just one positive $j\le n/\ln n$ coprime to $p-1$ such that $g=h^{j^{-1}\bmod(p-1)}$ escapes the counted set. This suffices at all but $o(\pi_n)$ primes along an unbounded sequence of $n$. In fact under failure there will be $h$ for which every such $j$ gives equality, even through $j\le cn$ for a fixed $c>0$. Every relation at $g$ below degree $kn$ then splits into vanishing parts modulo $kj$.

In both forms the criterion asks for one fixed choice of $k$. Under growth we may choose $k$ so large that the equality never holds.

The analytic input is the [uniform prime ideal estimate (1)](prime-ideal-counts-at-exponential-degrees.md), which uses [Cureton and Thorner, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2610.00200v2#page=3). We combine it with the [large prime argument for independent units](../2026-12-13/primitive-roots-from-a-fixed-list-of-independent-small-units.md#large-prime-divisors-of-the-index). Only a fixed number of units is needed, independent of the degree of their common splitting field. This gives a positive proportion of primes in each interval without the GRH hypothesis of the [earlier lifting argument](../2026-12-13/the-smallest-binary-growth-rate-among-primitive-roots.md#lifting-all-the-way-to-primitive-generators).

## Many independent conjugates from one unit

Put $H(\beta)=\ln M(\beta)$ and $u=(\ln 2)/68$. Failure of growth supplies nontorsion units of arbitrarily small $H$ by the [all-prime bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). We can require that no two distinct conjugates of $\beta$ have a root-of-unity quotient. Indeed group conjugates by this equivalence relation and take the product in each class. The classes have equal size and yield one orbit of nontorsion units with the same log measure, since the moduli within each class agree. Quotients of two products cannot be torsion since that would make the original representatives have torsion quotient. The resulting degrees are unbounded as $H$ tends to zero, by the coefficient bounds in each bounded degree and the fact that $H=0$ forces torsion by applying finiteness to powers.

Let $R$ be the rank of the multiplicative group generated by the conjugates modulo torsion. The Galois group of the splitting field acts faithfully on this free abelian group. Indeed an element acting trivially would map each conjugate to one with torsion quotient, hence fix all of them. A finite subgroup of $\mathrm{GL}_R(\mathbb Z)$ injects under reduction modulo three. Otherwise its kernel contains a matrix of prime order $q$ of the form $I+3^s M$ with $s\ge1$ and $M$ nonzero modulo three. For $q\ne3$ its $`q`$th power differs from $I$ by $q3^sM$ modulo $3^{s+1}$. For $q=3$ the difference is $3^{s+1}M$ modulo $3^{s+2}$. Both contradict the order. Consequently

~~~math
           [\mathbb Q(\beta):\mathbb Q]\le 3^{R^2}.
~~~

Thus for any fixed $r$ a single sufficiently large degree supplies $r$ independent conjugates. When the minimal polynomial already stays irreducible under every power substitution this suffices for the algebraic part of the argument.

### Choosing the size of the support

We will obtain, from one such $\beta$, a unit $\alpha$ with $r$ independent conjugates and minimal polynomial $P$ such that $P(T^b)$ is irreducible for **every** positive integer $b$. Moreover we can put $H(\alpha)$ in any prescribed open interval $(H_-,H_+)$ with

~~~math
             0\lt H_-\lt H_+<\min(u,(\ln 2)/k).
~~~

For the original converse take $H_+<\delta$. For the window take $A(\ln 2)/k<H_-<H_+<B(\ln 2)/k$, possible for $k\ge68$.

Use the [root of unity construction](tuning-the-collision-rate-by-roots-of-unity.md#taking-an-exact-root-before-multiplying-by-powers-of-two-and-three) with its parameter $u$ there equal to one. To specify the adjustment, write $F=\mathbb Q(\beta,i,\zeta_3)$ with $i^2=-1$ and $\zeta_3$ of order three, and $D_0=[F:\mathbb Q(\beta)]\le4$. Take a primitive root of unity $\rho$ of order the part of $|\mu(\mathbb Q(\beta))|$ coprime to six. Choose the maximal $s$ coprime to six with $v^s=\beta\rho$ in $F$. Choose $\omega$ generating the roots of unity of $F$ of order supported on two and three. The cited construction proves for any $l=2^a3^b$ with $a,b\ge1$ that

~~~math
             \alpha=\omega v^l,\qquad H(\alpha)=D_0 l H(\beta)/s
~~~

has the required irreducibility. The $r$ independent conjugates of $\beta$ give $r$ independent conjugates of $\alpha$ by extending their embeddings to $F$ and using that $\alpha^s$ is $\beta^l$ times a root of unity. The faithfulness argument is applied to $\beta$ before twisting.

To arrange the stated interval, the ratio $H_+/H_->1$ may be arbitrarily close to one. Choose positive integers $a_0,b_0$ such that $1<3^{b_0}/2^{a_0}<H_+/H_-$ by irrationality of $\ln 3/\ln 2$ and density of irrational rotations. Start with $3\cdot 2^a$ just below $Y=s H_-/(D_0 H(\beta))$ and multiply by this ratio until strictly exceeding $Y$. Since the starting value is at least $Y/2$, the number of steps is bounded in terms of the ratio alone. Taking $H(\beta)$ sufficiently small leaves a positive power of two throughout. The result is the required $l$.

For any nontorsion unit $\gamma$ there is an exact lower bound

~~~math
                    \ln|S_m(\gamma)|\ge m\min(H(\gamma),u).
~~~

Indeed fix $m$ and reduce at arbitrarily large primes split completely in a normal closure, avoiding the finitely many primes killing any $\gamma^j-1$ for $1\le j<m$. If the bound failed, the all-prime bound at length $m$ would give units of degree at most $m/40$ and log measure at most $\ln|S_m(\gamma)|/m<H(\gamma)$ reducing to the same element. Only finitely many minimal polynomials are possible. A polynomial from this finite list would have zero resultant with the minimal polynomial of $\gamma$ since infinitely many primes divide the resultant. This contradicts the strict measure inequality.

## Simultaneous reductions of bounded index

Take $r=1000^2+J$ independent conjugates $\alpha_i$ of the unit $\alpha$ just constructed. Write $H_i=H(\alpha_i)=H(\alpha)$. Fix a finite Galois extension $K/\mathbb Q$ of degree $D$ containing these units, their $`k`$th roots, the $`k`$th roots of unity and the prescribed field. For $p$ split completely in $K$, fix a prime above $p$ and let $y_i$ be the reductions of the units there. The indices

~~~math
 I_i=\frac{p-1}{\mathop{\mathrm{ord}}_p(y_i)}
~~~

are multiples of $k$ once $p>k$. Indeed $k\mid p-1$ and each $y_i$ is a $`k`$th power.

We show that for some fixed integer $T$ and at least $\pi_n/(2D)$ primes in the interval for every sufficiently large $n$, the prime splits completely and at **each** prime above it all but at most $999^2$ indices divide $T$. We also impose a coprimality condition below. The uniform estimate gives $(1/D+o(1))\pi_n$ split primes to start, since each unramified rational prime with a degree-one prime in $K$ splits completely.

### Large divisors

Let $\eta=1/1000$ and $Y=X^{1-\eta}$. Suppose a prime $\ell>X^\eta$ divides $L=1000$ of the indices at the same place. The corresponding reductions lie in the cyclic subgroup of order $(p-1)/\ell\le Y$. Two different products on this sublist with exponents from $0$ to $\lceil Y^{1/L}\rceil$ must agree. Thus $p$ divides the nonzero integer

~~~math
 N_{K/\mathbb Q}\left(\prod_{i\text{ in sublist}}\alpha_i^{v_i}-1\right)
 \quad\text{for some }0<\|v\|_\infty\le\lceil Y^{1/L}\rceil .
~~~

Integrality uses the unit condition and nonvanishing uses independence. Each absolute norm has logarithm $O(Y^{1/L})$ by bounding the product over embeddings. There are $O(Y)$ vectors and a fixed number of sublists. All such primes together number

~~~math
 O\left(X^{(1-\eta)(1+1/L)}\right)=O(X^{1-10^{-6}})=o(\pi_n).
~~~

There are at most $999$ distinct prime divisors of $p-1$ exceeding $X^\eta$. Outside this exceptional set at most $999^2$ indices at any one place have a divisor of this kind.

### Intermediate divisors

For each $i$ and all sufficiently large primes $\ell$, put $E=K(\mu_\ell,\alpha_i^{1/\ell})$. Then

~~~math
 [E:K]=\ell(\ell-1),\qquad \ln|\Delta_E|=O_K(\ell^2\ln\ell).
~~~

Indeed $K$ is unramified at all sufficiently large $\ell$ and the cyclotomic field is totally ramified there, so adjoining $\mu_\ell$ has degree $\ell-1$. The unit $\alpha_i$ can be an $`\ell`$th power in $K$ for only finitely many $\ell$ by bounded height in a fixed field. Taking a norm down an extension of degree $\ell-1$ shows that it remains a nonpower after adjoining $\mu_\ell$. Adjoining its $`\ell`$th root now gives a splitting field with group a nontrivial subgroup of the group of order $\ell$, hence degree $\ell$. In the two steps the relative discriminants divide the polynomial discriminants of $\Phi_\ell$ and $T^\ell-\alpha_i$, respectively. These generate ideals dividing $(\ell^{\ell-2})$ and $(\ell^\ell)$ since $\alpha_i$ is a unit. The tower formula gives the asserted bound.

Choose a fixed $w$ above the finitely many exceptions for all $i$. For $w<\ell\le X^\eta$ both $[E:\mathbb Q]$ and $\ln|\Delta_E|$ are at most $X^{1/150}$ for all sufficiently large $n$, uniformly since $2\eta<1/150$. If $\ell\mid I_i$ at even one prime of $K$ above a split $p$, then $p\equiv1\bmod\ell$ and $y_i$ is an $`\ell`$th power. The polynomials split with simple roots modulo this prime and lift over $\mathbb Q_p$, since $p\ne\ell$. Thus this one prime splits completely in $E/K$, giving at least $\ell(\ell-1)$ degree-one primes of $E$ over $p$. Normality over $\mathbb Q$ is unnecessary. By the uniform prime ideal estimate the number of rational primes discarded here is at most

~~~math
 2r\pi_n\sum_{\ell>w}\frac1{\ell(\ell-1)}
 \le \frac{2r\pi_n}{\lfloor w\rfloor}<\frac{\pi_n}{10D}
~~~

after increasing $w$ once. The constants $K,r,w$ are fixed before $n$ increases.

### Small divisors and coprimality

For each prime $\ell\le w$ choose a fixed integer $a_\ell$ so large that $\sum_{\ell\le w}2/\varphi(\ell^{a_\ell})<1/(10D)$. Discard primes $p\equiv1\bmod\ell^{a_\ell}$ for any such $\ell$. Counting degree-one primes in the fixed cyclotomic fields bounds the cost by $\pi_n/(10D)$. The remaining indices with no large divisor all divide

~~~math
                    T=\prod_{\ell\le w}\ell^{a_\ell}.
~~~

We will need many integers $j$ in a short interval coprime to $p-1$. For fixed $z$ let $\rho=\prod_{\ell\le z}(1-1/\ell)$ over primes. Then $\rho\gg z^{-1/2}$ by including all odd integers from $3$ to $z$ in the product and summing their reciprocal series in the logarithm. The uniform estimate for the cyclotomic fields of prime conductor $\ell\le X^\eta$ gives

~~~math
 \frac{1}{\pi_n}\sum_{X/2\lt p\le X}
     \sum_{\substack{\ell\mid p-1\\\ell>z}}\frac1\ell
 \le \frac{2}{\lfloor z\rfloor}+1000X^{-\eta}
~~~

with both sums over primes. Indeed a prime $p\equiv1\bmod\ell$ contributes $\ell-1$ prime ideals, and the very large divisors are bounded in number. For $z$ sufficiently large and fixed we can discard primes with inner sum above $\rho/8$ at cost below $\pi_n/(10D)$. For any fixed $c>0$, at every remaining prime the number of integers

~~~math
            cn/2\lt j\le cn,\qquad (j,p-1)=1                              \tag{3}
~~~

is at least $\rho cn/4$ for all sufficiently large $n$. Periodicity leaves $\rho cn/2-O_z(1)$ integers avoiding every prime through $z$, and larger factors of $p-1$ remove at most $\rho cn/8$. The accumulated exclusions leave at least $\pi_n/(2D)$ split primes with the required properties.

## Exact binary partitions through width kn

Write $d_i=[\mathbb Q(\alpha_i):\mathbb Q]$ and $P_i=P$ for their minimal polynomial. Put $D_m(x)=S_m(x)-S_m(x)$, the set of signed readings. The elementary packing bound is

~~~math
                  |S_m(\alpha_i)|\le |D_m(\alpha_i)|\le (1+2m)^{d_i}e^{mH_i}.
~~~

Indeed in the embedding space with one representative per complex pair, distinct values are at least one apart in the maximum of the real and complex absolute values by the integral norm. In each coordinate $\sigma$ the values are bounded by $m\max(1,|\sigma(\alpha_i)|)^m$. Compare volumes of disjoint open balls of radius $1/2$ with the containing product of intervals and discs enlarged by $1/2$. In particular since $H_i<\ln 2$ there exists a first degree $a_i\ge1$ of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ vanishing at $\alpha_i$.

For $b\ge1$ and $\gamma^b=\alpha_i$, split $m$ positions into classes modulo $b$. The exact sums are independent across these classes since $P_i(T^b)$ is irreducible and $1,\gamma,\ldots,\gamma^{b-1}$ form a basis over $\mathbb Q(\alpha_i)$. Applying the packing bound on each class and then concavity of the logarithm gives, together with the exact lower bound and $H(\gamma)=H_i<u$,

~~~math
       mH_i\le\ln|S_m(\gamma)|\le\ln|D_m(\gamma)|
             \le mH_i+d_i b\ln(1+2m/b).                              \tag{4}
~~~

The first signed relation at $\gamma$ has degree $ba_i$, since any relation gives a nonzero relation in at least one class when read at $\alpha_i$ and substitution realizes that degree.

Fix $c>0$ sufficiently small that $Tc\max_i a_i\le1/2$ and

~~~math
                 \max_i d_i\, Tc\ln(1+2/(Tc))\lt H_+-H(\alpha).
~~~

This is possible since $t\ln(1+2/t)$ increases from zero for $t>0$. For $1\le b\le Tcn$ and $m=n,kn$, the upper bound in (4) is strictly below $H_+m$. We can preserve **all** labeled binary collisions through width $kn$ for all these $b$ outside $o(\pi_n)$ primes. Indeed for each $i,b$ there are fewer than $e^{H_+kn}$ distinct signed readings at width $kn$. Counting the values of the differences directly saves a factor of two in the exponent. Each nonzero signed reading has absolute norm from $\mathbb Q(\gamma)$ with logarithm at most

~~~math
                   bd_i\ln(kn)+knH_i .
~~~

This follows by bounding a signed word at each conjugate and using $\ln M(P_i(T^b))=H_i$. Exclude the prime divisors of all these norms. Their total number is $O(n^2\ln(kn)e^{H_+kn})=o(\pi_n)$ since $kH_+<\ln 2$. For every remaining prime, sending $\gamma$ to **any** root of $P_i(T^b)$ modulo $p$ defines a homomorphism on $\mathbb Z[\gamma]$. An extra collision would annihilate one of the differences, forcing divisibility of its norm. Shorter words are included by padding with zeros.

## Lifting to primitive roots without losing the order

Fix one place at each retained prime and choose $J$ of the indices with $k\mid I_i\mid T$. There exists a primitive root $h_i$ with $h_i^{I_i}=y_i$. In fact $y_i$ is the $`I_i`$th power of a fixed generator raised to an exponent invertible modulo $(p-1)/I_i$. Lift this exponent to a unit modulo $p-1$ by imposing residue one at the missing prime factors.

For each $j$ from (3), take

~~~math
              g=h_i^{\,j^{-1}\bmod(p-1)},\qquad b=I_i j .
~~~

Then $g$ is primitive, $g^b=y_i$, $k\mid b$ and $b\le Tcn$. Distinct $j$ give distinct $g$ since $cn<p-1$ eventually. The preserved partitions give $\ln|S_n(g)|<H_+n$ and first signed relation degree $ba_i\in[cn/2,n/2]$. Every signed relation of degree below $kn$ at $g$ comes from one at $\gamma$, splits into vanishing parts modulo $b$ and therefore also modulo $k$. This is the equality in (1).

For the window, (4) gives $knH_-<\ln|S_{kn}(g)|<knH_+$. Since $(n-1)\ln 2<\ln p\le n\ln 2$, this gives $p^A<|S_{kn}(g)|<p^B$ eventually. Also all the partition and support conclusions apply to every $1\le j\le cn$ coprime to $p-1$ with the same $h_i$. The lower cutoff in (3) only serves to count the family and bound the first degree from below. Since $kj\mid b$, the vanishing holds class by class even modulo $kj$. This proves the test asking for one successful $j$ for each $h$.

Finally fix $\tau<\sigma<1/(J+1)$. For every sublist of $J$ units discard all primes dividing the norm from $K$ of $\prod_i\alpha_i^{w_i}-1$ with $`0<\|w\|_\infty\le X^\sigma`$. As in the large divisor argument this costs $O(X^{(J+1)\sigma})=o(\pi_n)$ primes. If (2) failed for a choice with $g_i^{b_i}=y_i$, raising to the product of the $b_i$ would give just such a relation on the $y_i$, since

~~~math
                 w_i=v_i\prod_{s\ne i}b_s,\qquad
                 \|w\|_\infty\le X^\tau(Tcn)^{J-1}\le X^\sigma .
~~~

This also ensures disjoint families for $J\ge2$. Thus one may take $c_1=1/(3D)$, $c_2=\rho c/4$ and $c_3=c/2$ for all sufficiently large $n$. This proves the converse. The remaining finite group problem is to establish (1) for one fixed $k$.
