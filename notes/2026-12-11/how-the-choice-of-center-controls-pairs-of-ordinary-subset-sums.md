# How the choice of center controls pairs of ordinary subset sums

For a rational number $a\ge1$ put
```math
 C_{n,a}(x)=\left\{a|A|-\sum_{i\in A}x^i:
                    A\subseteq\{0,\ldots,n-1\}\right\}.
```
At a prime exclude the denominators of the centers in use. A pair at gap $q$ means that both $t$ and $x^q t$ belong to this set for some $t\ne0$. At center two and gap one, a pair forces $|S_n(x)|\ge p^{0.40357}$ on a density-one set of primes apart from multiplicative orders one and six. For a fixed Salem number there is an explicit critical center above which all ordinary pairs have bounded weight, regardless of the width. The same center exactly controls which rational centers admit pairs arbitrarily far along the sites when repetitions are allowed.

## Two ordinary sums suffice at center two

Set $n=\lfloor\log_2 p\rfloor$, and let $S_n(x)$ denote the subset sums of the first $n$ powers starting at exponent zero. Write $\delta=0.40357$. Outside $X^{2\delta+o(1)}$ primes per dyad $X<p\le2X$, simultaneously for every $x\in\mathbb F_p^\times$ of order different from one and six,
```math
       t,xt\in C_{n,2}(x),\quad t\ne0
                   \quad\Longrightarrow\quad |S_n(x)|\ge p^\delta .
```
In the small-support branch use the exact native binary partition at a bounded-measure unit $y$, including cyclotomic labels. Record the cardinality and endpoint of each word. Differences between two records testing the pair have the form $(2\ell-V(y))-y(2m-U(y))$. Sieve the nonzero norms over at most $2^{2\delta n+o(n)}$ tests, exactly as in the three-point argument. This gives a nonzero pair at the same unit. At each embedding $z$ with $|z|\le1$, the first and second element of the pair lie respectively in the disks centered at $2m,2\ell$ of radii $m,\ell$. Since both weights are positive, each disk lies within arguments $[-\pi/6,\pi/6]$. Consequently $|\arg z|\le\pi/3$. If $y$ is reciprocal, all embeddings then have positive real part. The sector estimate, nonreciprocal measure isolation and binary support bound in the cited proof give the exponent above. [Exact partition, sector estimate and numerical constants](three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#numerical-exponent-for-three-consecutive-ordinary-sums)

At a root of unity this sector allows only orders one and six by the primitive-residue argument in that proof. At one take $t=1$. At order six take $t=2-x$, for which $xt=2-x^{-1}=2-x^5$. The ordinary supports there grow at most quadratically in $n$. For an unbounded-order example let $y$ be the inverse plastic number, so $y^2+y^3=1$. Direct reduction modulo $Y^3+Y^2-1$ gives
```math
             y(2-y^8)=2-y^2,\qquad y(3-y^{13})=3-y,
                  \qquad y(4-y^{13})=4-1.
```
Thus even with one selected site in each of the two sums, the best center-two exponent is at most $\log_2(1/y)=0.40568523\ldots$, by the positive-density reduction example in the same proof. The disk argument for any fixed rational $a>1$ bounds $|\arg z|$ by $2\arcsin(1/a)$ at these embeddings. In particular the same $0.40357$ exponent applies at every fixed $a>\sqrt2$ outside the two orders above. At $a>2$ the sixth roots are excluded by the narrower sector.

## The critical center at a Salem number

Fix a Salem number $\beta>1$, its contracting real conjugate $r=\beta^{-1}$, a positive integer $q$, and put $s=r^q$. Let $z$ range over one member of each pair of nonreal conjugates on the unit circle. Set
```math
                       D=\max_z |s-z^q|,\qquad a_*=(1+s)/D .
```
Every $z^q$ differs from $-1$, so $`a_*>1`$. In fact $`a_*^2`$ is irrational. For a maximizing $z$ put $T=s+s^{-1}>2$ and $T'=z^q+z^{-q}$. The formula for $D$ gives
```math
                      T'+2=(1-a_*^{-2})(T+2).
```
The numbers $T,T'$ are conjugate in the splitting field. If the factor on the right were rational, iteration of an automorphism carrying $T$ to $T'$ would force a real number strictly between zero and one to have a positive power equal to one.

For a rational $a\ge1$, each of the following holds.

* If $`a<a_*`$ then for every $I\ge1$ there are two nonzero sums of the generators $a-\beta^i$, supported at indices $i\ge I$, at ratio $\beta^q$, using finite nonnegative integer multiplicities.
* If $`a>a_*`$ then beyond a finite $I$ there is no such pair even with arbitrary nonnegative multiplicities. For ordinary sums the weights of every pair are bounded independently of its sites, and existence at any width is decidable by a finite search with an explicit cutoff below.

For the first assertion work in $\mathbb Q(\beta)\otimes_{\mathbb Q}\mathbb R$. Suppose that a nonzero real linear form $L$ is nonnegative on both families $a-\beta^i$ and $-\beta^q(a-\beta^i)$ for every $i\ge I$. Then $u_j=L(\beta^j)$ is bounded on both sides eventually, so its coefficient at the expanding place vanishes. It has the form
```math
                  u_j=c r^j+\sum_z\mathop{\rm Re}(b_z z^j).
```
The neutral phases are jointly dense on their product torus. Indeed in a multiplicative relation among these chosen $z$ take a field automorphism sending a member of nonzero exponent to $\beta$. Its reciprocal was not among the other factors, and all other images have modulus one, a contradiction. Characters give the asserted joint density. With $S=\sum_z|b_z|$ this gives $\limsup u_j=S$, $\liminf u_j=-S$. The two families of inequalities imply $a u_0\ge S$ and $a u_q\le -S$. Subtract the second from $s$ times the first to obtain
```math
         (1+s)S\le a\sum_z\mathop{\rm Re}(b_z(s-z^q))\le a D S .
```
For $`a<a_*`$ this forces $S=0$, and the same inequalities then force $c=0$. By compactness of the sphere of forms, some finite collection of the generators already lies in no closed half-space through zero. Its convex hull contains zero in its interior. The vectors have rational coordinates in the power basis, so a nontrivial nonnegative rational dependence exists. Clear denominators. Evaluation at $r$ makes all the first-family generators strictly positive and all the second-family ones strictly negative, ensuring that both resulting sums are nonzero.

For the converse, let $m,\ell$ denote the two total multiplicities and use the relation $\beta^q(a m-U)=a\ell-V$, where $U,V$ are the two uncentered sums. In a tail starting at $I$, the contracting place gives $a|\ell-sm|\le r^I(\ell+sm)$. Thus $\ell/m$ tends uniformly to $s$ as $I$ grows. At every neutral place we have $a|z^q-\ell/m|\le1+\ell/m$. If pairs existed for an unbounded sequence of tails this would imply $aD\le1+s$.

For a genuine binary pair at arbitrary sites the contracting sums are bounded by $1/(1-r)$, giving $a|\ell-sm|\le C$ for $C=(1+s)/(1-r)$. At a maximizing neutral place the same triangle inequalities give
```math
            m\big(aD-(1+s)\big)\le C(1+1/a),\qquad
            \ell\le sm+C/a .
```
This bounds both weights whenever $`a>a_*`$. For example at Lehmer's Salem number and $q=1$, the critical center lies between $1.01438535712771885$ and $1.01438535712771886$. [Polynomial and numerical checks](verify_centers_of_ordinary_salem_pairs.py)

## Finite search for distinct-site pairs above the critical center

Write $a=h/b$ for positive integers $h,b$. From the preceding bounds choose an integer $W$ bounding $m+\ell$. The polynomial identity
```math
             h(\ell-m\beta^q)-b V(\beta)+b\beta^q U(\beta)=0
```
has total coefficient one-norm at most $K=(h+b)W$. Include the formal anchor sites $0,q$ and use the full list of site exponents in this identity before combining like terms, including sites whose coefficients cancel. For a gap from $j$ to $j+G$ with $j\ge q$, the lower part at the expanding root has magnitude at most $K\beta^j$. The higher part is $\beta^{j+G} H(\beta)$ with $H$ integral of coefficient cost at most $K$. Unless $H(\beta)=0$, its magnitude is at least $\beta^{j+G}K^{-(d-1)}$, by the norm in degree $d$ and the bounds by $K$ at all the other embeddings. Thus a gap with $\beta^G>K^d$ splits the identity into two zero parts. Shift all sites above this gap down together until the gap is one. This preserves both cardinalities, distinctness within either word, and the anchor sites. The shifted exponents of $U$ remain at least $q$. Iterate. With $L=\max(1,\lceil d\ln K/\ln\beta\rceil)$ the maximum site after compression is at most $q+(W+1)L$. At $a>1$ and positive weight both centered sums remain nonzero at the contracting place. This proves the claimed finite search without requiring a bound on the original width.

## Two ratios from different cardinality layers

Return to the original center one. Mark every $b=m-U(x)\in B_n(x)$ by the number $m$ of selected sites in its particular word. Different markings of the same endpoint are permitted. Write four nonzero marked values as $b_i=m_i-U_i(x)$ and $c_i=\ell_i-V_i(x)$ for $i=1,2$, and let $N=m_1+m_2+\ell_1+\ell_2$. If
```math
                  c_1/b_1=c_2/b_2,\qquad
           L=|m_1\ell_2-m_2\ell_1|/N ,
```
then for all sufficiently large primes on a density-one set and all $x$ of order greater than $n^2$ one has
```math
                   \log_2 |S_n(x)|\ge (\ln2)(L-2)/8 .
```
The common ratio is arbitrary in the prime field. Thus two ratios of centered sums can force a uniform positive exponent when the four weights are proportional to $n$ and the two weight ratios differ by an absolute amount. This condition also applies where all triples at exponents $0,1,2$ are absent.

To see this, use $\delta=1/5$ in the exact-partition sieve above. Above $p^\delta$ the conclusion holds directly since $L\le n$. Below this threshold the bounded-measure nontorsion unit label $y$ has degree $d<n$ and preserves the binary partition. The order bound excludes all cyclotomic labels. At each label test all quartets of weight and endpoint records for the difference of the two products obtained by clearing $c_1/b_1=c_2/b_2$. A nonzero native difference has polynomial log norm: the degree of a representative is less than $2n$ and its coefficient one-norm is at most $8n^2$. This costs at most $X^{4\delta+o(1)}$ primes per dyad, uniformly over all common ratios. Thus the products agree natively outside the stated exceptional primes.

Apply Dimitrov's house theorem to the algebraic unit $y^{-1}$. It has a conjugate of modulus at least $2^{1/(4d)}$, so some conjugate $z$ of $y$ has $b=(1-|z|)^{-1}\le 1+4d/\ln2$. Each of the four uncentered ordinary sums at $z$ has magnitude at most $b$. Expansion of the product identity gives $|m_1\ell_2-m_2\ell_1|\le N b+2b^2$. If $b\le N/2$ this implies $L\le2b$. Otherwise $L\le N<2b$ directly. The first $d$ powers are independent over $\mathbb Q$, so the native and modular supports have at least $2^d$ elements. Combining the inequalities gives the assertion. [Dimitrov, Theorem 1](https://arxiv.org/pdf/1912.12545)

One pair compared at two different markings, or the multiplicative relation between four distinct endpoints, are both covered by this proof. In particular on a sequence with $n^{-1}\log |S_n(x)|\to0$ where these sieves hold, ratios between linearly weighted words determine the ratios of their weights to within $o(1)$, uniformly in the residues. The argument supplies a sufficient growth condition. It leaves open whether such a discrepancy must occur at every high-order multiplier with slow growth.

For any fixed nontorsion algebraic unit $y$ with $M(y)<\sqrt2$, the same observation also limits this test. Every modular ratio equality of the indicated type at every sufficiently large reducing prime already holds at $y$. The cleared polynomial has degree at most $2(n-1)$ and coefficient one-norm at most $8n^2$, so the norm of a nonzero discrepancy is bounded by $(8n^2)^d M(y)^{2n}<p$ for fixed $d$. The native contracting inequality bounds $L$ uniformly in $n$. This includes all high-order reductions of Lehmer's number. A discrepancy with $L$ proportional to $n$ cannot be a necessary condition for positive growth there: the expanding real embedding at Lehmer's number already gives exponentially many sums by the unit gap argument, and ordinary binary equalities also lift by the same norm estimate. [Unit gap argument for real roots between one and two](three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#absence-of-triples-is-compatible-with-an-original-exponent-arbitrarily-close-to-one)

## Which units can have unbounded weights even at center one

Let $y$ now be any nontorsion algebraic unit and keep $q\ge1$ fixed. For every ordinary pair at rational center $a\ge1$, evaluation at a contracting conjugate $z$ gives
```math
         a|\ell-m z^q|\le(1+|z|^q)/(1-|z|) .
```
Consequently unbounded weight in ordinary pairs forces **all** the strict contracting conjugates of $y$ to have the same $`q`$th power, and that power must be positive real. Indeed $\ell/m$ approaches $z^q$ as $m$ tends to infinity. Bounded $m$ also bounds $\ell$ at any one contracting conjugate. There is at least one such conjugate by the unit norm and Kronecker's theorem. In the exceptional situation $y^{-q}$ has precisely one conjugate outside the unit circle, and that conjugate is positive real. It is therefore a Pisot or Salem number. If it has any neutral conjugate, the reciprocal polynomial shares that root by complex conjugation; irreducibility then gives reciprocity and just one strict contracting conjugate as well.

In all other cases both weights are effectively bounded. Two distinct contracting powers $z^q,w^q$ bound $m$ by adding their two error inequalities and dividing by $a|z^q-w^q|$. A nonreal or negative real contracting power bounds $m$ by dividing the single error bound by $a$ times its positive distance to the nonnegative real ray.

The width compression also applies to every algebraic unit here. At each exterior conjugate $w$ the equation across a gap gives $|H(w)|\le K|w|^{-G}$. At all other conjugates $|H(w)|\le K$. Thus $|N(H(y))|\le K^d/M(y)^G$. A gap with $M(y)^G>K^d$ again splits the relation and admits the same compression. For $a=1$ first omit index zero from both subsets since that generator vanishes. The compression above $q$ then keeps all used indices positive, so a nonempty word has positive real part at a contracting embedding. This yields an effective decision for the original nonzero, no-repetition pair at all the stated labels, without a width bound as input. For the fixed-label case of a putative reciprocal unit below the plastic number and $q=1$, unbounded weights force it to be conjugate to a Salem number. [Tail and bounded-weight estimates at center one](when-a-pair-of-ordinary-centered-subset-sums-can-occur-arbitrarily-late.md)
