# The prime power images of a degree record

## Simultaneous separation after reduction

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$, of degree $d$, such that no quotient of distinct conjugates is a root of unity. This holds at every strict degree record for positive log Mahler measure, as recalled below. Write

~~~math
 \begin{aligned}
    H&=\ln M(P),& J&=\ln d,& L&=\ln J,
    \\ M&=J/L,& X&=J^2/L,& h&=H M^3.
 \end{aligned}
~~~

We work as $d\to\infty$ with $h$ bounded. A prime exponent below is a prime number $q$, and $\ell$ is an arbitrary auxiliary prime at which we reduce. Take a fixed $`0<c<4/3`$, and put

~~~math
 \mathcal P=\{q\le cX:q\text{ prime}\},\qquad
 k=|\mathcal P|\sim(c/2)M^2,\qquad N=dk .
~~~

Consider the $N$ inputs $(i,q)$ consisting of a root $`y_i`$ of $P$ in $`\overline{\mathbb F}_\ell`$, **counting multiplicity**, and an exponent in $\mathcal P$. Their outputs are $`y_i^q`$. Let $`b_\ell`$ be the number of inputs one must remove to leave distinct outputs, namely $N$ minus the number of distinct outputs.

Suppose $h\to9/4$. Then

~~~math
 \boxed{\displaystyle
                    \sum_\ell b_\ell\ln\ell=o(NJ).}                    \tag{1}
~~~

In particular, for each fixed $\epsilon>0$, simultaneously at **every** $\ell\ge d^\epsilon$, all but $o(N)$ inputs have distinct outputs after deletions. The sum of the required deletions over those primes is $o(N)$. There is no separability assumption after reduction.

At each prime, even a fixed small one, let $A$ be any nonempty subset of the **distinct** roots of the reduction. Then

~~~math
 \boxed{\displaystyle
 \left|\bigcup_{q\in\mathcal P}\{y^q:y\in A\}\right|
       \ge \frac{(k|A|)^2}{k|A|+o(NJ)/\ln\ell}.}                      \tag{2}
~~~

The error can be taken nonnegative and the same for all $A,\ell$. For $`|A|\ge\delta d`$ with fixed $\delta>0$, the left side divided by $dJ/L^2$ tends to infinity uniformly. For such sets at $\ell\ge d^\epsilon$ it is $`(1-o(1))k|A|`$.

For example, take a root $y$ of a factor irreducible over $`\mathbb F_\ell`$ of degree $t\ge\delta d$. The elements $y^q$ for $q\in\mathcal P$ must lie in a number of distinct Frobenius orbits whose ratio to $J/L^2$ tends to infinity. Indeed take for $A$ the $t$ conjugates of $y$. Their images at each $q$ form one orbit of size at most $t$. If $r$ is the multiplicative order of $y$, the orbit count is exactly the number of distinct orbits of the exponents $q\bmod r$ under multiplication by $\ell$. This description includes $q$ dividing $r$. At $\ell\ge d^\epsilon$ the number of these orbits is $(1-o(1))k$.

A quantitative form below gives a gain in the leading coefficient $9/4$ if there are enough coincidences. We do not know how to force them.

## The discriminant of the product

Let $`P_q`$ be the minimal polynomial of $\alpha^q$. Its roots are the $`q`$th powers of the conjugates of $\alpha$, all distinct by hypothesis. The different polynomials, including $P$, have disjoint roots since the absolute logarithmic heights are $qH/d$ and $H/d$, respectively. Put

~~~math
 Q=\prod_{q\in\mathcal P}P_q,\qquad f=1-3c/4,\qquad
 Z=\sum_{q\in\mathcal P}\left(\ln|\mathop{\mathrm{Res}}(P,P_q)|-d\ln q\right).
~~~

Here $\deg Q=N$. Every summand of $Z$ is nonnegative since $`P_q\equiv P\bmod q`$ by Frobenius, so $`P_q(\alpha)`$ belongs to $q\mathbb Z[\alpha]$. The main inequality is

~~~math
 \boxed{\begin{aligned}
 h\ \ge\ \frac94
   &+\frac92\,\frac{\ln|\mathop{\mathrm{disc}}P|}{dJ}
    +\frac{81c}{16} f^2\,\frac{\ln|\mathop{\mathrm{disc}}Q|}{NJ}
   \\ &+\frac{27}{2} f\,\frac{Z}{dMJ}-o(1).
 \end{aligned}}                                                       \tag{3}
~~~

This uses the **whole product** $Q$. Its discriminant includes the resultants between distinct powered polynomials as well as their individual discriminants.

To prove (3) use the [folded confluent Vandermonde estimate](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Include all primes $q\le4X/3$, and take weights

~~~math
             u_1=1,\qquad
             u_q=\frac{3}{2M}\left(1-\frac{3q}{4X}\right).
~~~

Use $`P_1=P`$, and write $`W=\sum u_i`$, $`U=\sum i u_i`$ and $`S=\sum u_i^2`$, including the index one. For precision, one may round each prime weight down to a multiple of $1/T$ for $T=\lceil J^{10}\rceil$ and keep the notation for the rounded weights. These changes are negligible in all the following asymptotics. The prime number theorem and partial summation give

~~~math
       W\sim M/2,\qquad U\sim 2M^3L/9,\qquad
       S\sim 3/2,\qquad 2\sum_q u_q\ln q\sim 2J .                    \tag{4}
~~~

Indeed with $Y=4X/3$, the three weight integrals on $[0,1]$ for the prime sums without log factor are the integrals of $1-t$, $t(1-t)$ and $(1-t)^2$, equal to $1/2,1/6,1/3$. The prime density is asymptotically $1/\ln Y$ in these integrals, and $\ln Y\sim2L$.

Use multiplicity $`T u_i`$ at each conjugate of $\alpha^i$. By the product formula for the squared determinant, its log divided by $T^2$ equals

~~~math
  \sum_i u_i^2 \ln|\mathop{\mathrm{disc}} P_i|
      +2\sum_{i\lt j}u_i u_j\ln|\mathop{\mathrm{Res}}(P_i,P_j)|.
~~~

The folded upper bound for this same expression is

~~~math
              dS\ln(dTW)+2dHWU .                                    \tag{5}
~~~

Indeed the unit-circle cost comes from Taylor rows of orders $a$ with norms at most $(dTW)^{a+1/2}$. Folding out the larger radius in each difference and using the maximum modulus principle on the adjacent radius ratios gives this cost on arbitrary circles, plus the sum of the radial contributions. Bounding the log of each larger radius by the sum of both positive log radii gives the second term in (5), since the sum of positive log radii at index $i$ is $iH$.

All discriminants and resultants in the product formula have absolute value at least one. Keep the first discriminant and all the forced factors $q^{d}$ between $P$ and $`P_q`$. On $\mathcal P$, the weights are at least $b=(3/(2M))f-1/T>0$ for large $d$. Thus the product formula gives the lower bound

~~~math
        \ln|\mathop{\mathrm{disc}}P|+2d\sum_q u_q\ln q
               +b^2\ln|\mathop{\mathrm{disc}}Q|+2b Z .                 \tag{6}
~~~

The prime sum still extends to $4X/3$. Divide (5) and (6) by $dJ$. The right side of (5) becomes $3/2+2h/9+o(1)$ since $\ln(TW)=O(L)$. The prime sum contributes $2+o(1)$ and $b^2 k\to9cf^2/8$. All normalized nonnegative terms in (6) are bounded by this comparison for fixed $c$, so replacing the coefficients by their limits incurs only $o(1)$. Rearranging gives (3).

## Local costs at every prime

For a monic integer polynomial $G$ with distinct roots in characteristic zero,

~~~math
 v_\ell(\mathop{\mathrm{disc}}G)\ \ge
      \ \deg G-\#\{\text{distinct roots of }\bar G\}.
~~~

Indeed the determinant of multiplication by $G'$ modulo $G$ equals the discriminant up to sign. The nullity after reduction is $\deg\gcd(\bar G,\bar G')$, at least the stated difference. Every lost rank gives a factor $\ell$ in the determinant by row reduction. The roots of $\bar Q$ are precisely the listed outputs with multiplicities, by reduction of the product in a splitting field. Thus

~~~math
                 \sum_\ell b_\ell\ln\ell\le\ln|\mathop{\mathrm{disc}}Q|.
                                                                         \tag{7}
~~~

This proves (1) by (3). For instance, if at a single $\ell\ge d^\epsilon$ one has $`b_\ell\ge\rho N`$, then $h\ge9/4+(81c/16)f^2\epsilon\rho-o(1)$. Also the same nullity argument for multiplication by $`P_q`$ modulo $P$ gives

~~~math
   \sum_\ell \ln\ell\!\sum_{\substack{q\in\mathcal P\\ q\ne\ell}}
             \deg\gcd(\bar P,\bar P_q)\le Z.                          \tag{8}
~~~

The omitted prime in each resultant is where we have already charged the full Frobenius divisibility. At $h\to9/4$ the right side is $o(dMJ)$, so for $\ell\ge d^\epsilon$ at most $o(M)$ exponents per prime can have a gcd accounting for a fixed positive fraction of the degree. The same bound holds for the total number of such pairs $(\ell,q)$ in that range with $q\ne\ell$.

A quadratic count gives more information at small primes. For each $\ell$ choose any subset $`A_\ell`$ of the distinct roots of $\bar P$. For $`z\in\overline{\mathbb F}_\ell`$ put

~~~math
        n_{\ell,z}=\#\{(y,q)\in A_\ell\times\mathcal P:y^q=z\}.
~~~

We claim the simultaneous estimate

~~~math
         \sum_\ell\ln\ell\sum_z n_{\ell,z}(n_{\ell,z}-1)
                              \le\ln|\mathop{\mathrm{disc}}Q|.          \tag{9}
~~~

Fix $\ell$ and pass to the ring of integers of a finite unramified extension of $`\mathbb Q_\ell`$ whose residue field contains all roots of $\bar P$. By Hensel factorization, $P$ splits there into monic factors $`G_y`$ indexed by the distinct residue roots, with $`\bar G_y=(T-y)^{m_y}`$ for their original multiplicities $`m_y`$. For each $(y,q)$ take the monic polynomial with roots the $`q`$th powers of the roots of $`G_y`$. Its coefficients are integral in the same ring by symmetric polynomials. Its reduction is $`(T-y^q)^{m_y}`$. These factors taken over all $y,q$ have product $Q$.

Every two distinct factors with equal output have resultant divisible by $\ell$ in that ring, since the reduced factors have a common root and $\ell$ is a uniformizer. Their resultant is nonzero and occurs squared in the discriminant of the product. The individual discriminants and all remaining resultants have nonnegative valuations. This proves (9) by counting ordered pairs, even if $P$ has ramified roots or $q=\ell$. In particular there is no need to assume valuation at least one for an individual difference of roots in a ramified extension.

Now take $`A_\ell=A`$ at the prime of interest. By Cauchy–Schwarz the number of outputs is at least

~~~math
          \frac{(k|A|)^2}
               {k|A|+\ln|\mathop{\mathrm{disc}}Q|/\ln\ell}.
~~~

This proves (2) with an explicit common error by (3). For $`|A|\ge\delta d`$ divide by $dJ/L^2$ and use $k\sim(c/2)J^2/L^2$. The resulting lower bound tends to infinity since the denominator before division is $o(NJ)$ uniformly in $\ell$. These estimates do not ensure that a fixed small prime has $\delta d$ distinct roots in the first place.

## Strict records and ordinary binary sums

Here a strict record means that $H$ is smaller than every positive log measure of an algebraic unit of degree less than $d$. To see why its conjugates satisfy our hypothesis, partition them by the equivalence relation that their quotient is a root of unity. By Galois transitivity all classes have the same size $e$. The product over a class is a root of unity times the $`e`$th power of a member. Products from distinct classes cannot have torsion quotient. The class products form one Galois orbit and give a nontorsion unit of degree $d/e$ having log measure exactly $H$, by adding the positive log radii. At a strict record this forces $e=1$.

For the finite version let $p$ be an $n$-bit prime, take $`x\in\mathbb F_p^\times`$ of order at least $n$ and write

~~~math
      g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
      \qquad h_n=g\left(\frac{\ln n}{\ln\ln n}\right)^3.
~~~

For any sequence with $g\to0$ the [degree bounds (5)–(6)](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) give a nontorsion unit $\beta$ reducing to $x$ with

~~~math
      d_0=[\mathbb Q(\beta):\mathbb Q]\ll n g^{4/3}/\ln(1/g),
             \qquad H_0=\ln M(\beta)\le(1+o(1))g .                   \tag{10}
~~~

Here one takes the factor belonging to the lifted unit there, and uses $X\le ns'$ in that proof. This part does not need its assumptions on the totient or proximity to a minimum. Form $\alpha$ by taking the product over the class of $\beta$ as above. Then $`H=H_0`$, $`d\le d_0\le n`$ and $d\to\infty$ by finiteness in bounded degree at bounded measure.

Suppose now $`h_n`$ stays bounded. This $\alpha$ satisfies the hypothesis on quotients and $`h\le h_n+o(1)`$ by monotonicity of $\ln d/\ln\ln d$ at large degrees. Thus (3) holds **with $`h_n`$ on the left**. If $`h_n\to9/4`$, then $h\to9/4$ and $\ln d\sim\ln n$ by (3) and $H\le(1+o(1))g$. In particular (1) and (2) apply to the whole family of reductions of this same class product. The next argument gives exact separation at the original prime over a larger range.

## Exact separation at the original prime

Assume only $g\to0$ and

~~~math
                    \frac{g^{4/3}\ln n}{\ln(1/g)}\to0 .              \tag{11}
~~~

This includes bounded $`h_n`$. For every fixed $\epsilon>0$ there exists $`c_\epsilon>0`$ such that the following holds for all sufficiently large inputs, at **every prime** $\ell\ge p^\epsilon$. Reduce the conjugates in a common splitting field at any prime above $\ell$. For $\gamma=\beta$ or $\gamma=\alpha$, with conjugates $`\gamma_i`$, and all **integer** exponents

~~~math
          1\le a,b\le Y=c_\epsilon g^{-7/3}\ln(1/g),
          \qquad
          \boxed{\displaystyle
            \bar\gamma_i^a=\bar\gamma_j^b
                       \ \Longleftrightarrow\ \gamma_i^a=\gamma_j^b .} \tag{12}
~~~

In particular for $\alpha$ all the pairs $(i,a)$ have distinct images. For $\beta$ equality requires $a=b$ and the quotient of the conjugates to have order dividing $a$. This version includes $x$ itself among the roots when $\ell=p$ and $\epsilon=1$.

Indeed take the squarefree union of the roots of the minimal polynomials of $\gamma^a$ and $\gamma^b$. Its monic polynomial $G$ is integral, of degree at most $`2d_0`$ and log measure at most $`2YH_0`$. The measure estimate follows by powering all conjugates, since retaining each distinct image just once can only lower the sum of positive log radii. The ordinary Vandermonde and Hadamard bounds give

~~~math
             \ln|\mathop{\mathrm{disc}}G|
                  \le 2d_0\ln(2d_0)+8d_0YH_0<\epsilon\ln p.
~~~

The first term is $o(n)$ by (10)–(11), and the second is $`O(c_\epsilon n)`$ by (10). Choose $`c_\epsilon`$ sufficiently small. The nonzero integral discriminant is therefore prime to $\ell$, which proves (12) without any union bound over the exponents.

At $\ell=p$, the class product $\alpha$ also reduces in $`\mathbb F_p`$ at the chosen prime. Indeed it belongs to $\mathbb Q(\beta)$ since the stabilizer of $\beta$ preserves its class. Taking $a=b=1$ in the discriminant argument for $\beta$ shows that $p$ does not divide the index of $\mathbb Z[\beta]$ in the ring of integers. Thus the two orders agree after localization at $p$, and the residue field at the chosen prime is generated by $x$, hence equals $`\mathbb F_p`$. The reduced class product is a root of unity times $x^e$, equal to $x$ when $e=1$.

These bounds restrict all auxiliary primes near $9/4$ and give (12) under (11) without a restriction on the multiplicative order beyond $n$. They do not force a positive absolute lower bound for $g$.
