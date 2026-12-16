# The product degree for eight sums of products of ordinary endpoints

For a prime $p$, let $n=\lceil\log_2p\rceil$ and let $S_x$ be the sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $S^{(r)}$ for all products of $r$ elements of a set $S$, with repetition allowed, and $JA$ for the sums of $J$ elements of $A$. Define $r_J(p,x)$ as the least positive integer $r$ with $J S_x^{(r)}=\mathbb F_p$, taking $+\infty$ when no such integer exists. Since $0,1\in S_x$, both operations can be padded.

Fix any nontorsion algebraic unit $\alpha$ with $0<H=\log M(\alpha)<\log2$. Let $s=\lim_{m\to\infty}m^{-1}\log|S_m(\alpha)|$ be its ordinary binary growth rate, where $S_m(\alpha)$ is the corresponding set of sums in the number field. At every sufficiently large prime and **every** scalar root $x$ of its minimal polynomial,

~~~math
   \left\lceil\frac{\log2}{H}\right\rceil
   \ \le\ r_8(p,x)\ \le\
   \left\lfloor\frac{\log2}{s}\right\rfloor+1
   \ \le\ \left\lceil\frac{\log2}{H}\right\rceil+1.                   \tag{1}
~~~

The same bounds hold if eight is replaced by any prescribed integer sequence $J_n\ge8$ with $\log J_n=o(n)$. If $s=H$, then the lower bound is the exact answer for every such budget. In particular the Salem number from Lehmer's degree-ten polynomial has $r_8(p,x)=5$ at every sufficiently large scalar reduction.

## Archimedean size, reduction and product multiplicities

Write $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$ and $R_\sigma=\max(1,|\sigma\alpha|)$ for each complex embedding. The product of all $R_\sigma$ is $e^H$. For any integer digit bound $B\ge1$, the evaluations of words of length $m$ with digits in $[0,B]$ form a set $E_m\subset\mathcal O_K$ with

~~~math
              |\sigma u|\le BmR_\sigma^{m-1}\qquad(u\in E_m).
~~~

The binary theorem uses $B=1$. Fixing $B$ gives the following common estimates for every fixed positive product degree $k$.

* At width $n$, the sum of $J$ such products has all its conjugates bounded by $J(Bn)^kR_\sigma^{k(n-1)}$. There are at most $O_K(1)J^d(Bn)^{kd}e^{k(n-1)H}$ possible algebraic integers in this box. For example, translate a bounded fundamental region of the Minkowski lattice about each point. The translates have disjoint interiors and lie in a box of volume at most a fixed multiple of the product of the displayed radii, counted twice at complex places. All radii are at least one.
* If $m=\lfloor tn\rfloor$ with fixed $0<t\le1$ and $ktH<\log2$, reduction at $\alpha\mapsto x$ is injective on $E_m^{(k)}$ at all sufficiently large $p$. Indeed every difference of two distinct products has nonzero absolute integral norm at most $(2(Bm)^k)^d e^{k(m-1)H}<p$. A coinciding reduction would make the norm divisible by $p$.
* The nonzero products satisfy

  ~~~math
         |E_m^{(k)}\setminus\{0\}|
          \ge (|E_m|-1)^k\exp\big(-O_{K,\alpha,B,k}(m/\log(2m))\big). \tag{2}
  ~~~

  To see this, fix a nonzero product $z$. Its absolute norm is at most $\exp(O_{K,\alpha,B,k}(m))$. The ideal of each factor divides $(z)$, whose number of ideal divisors is at most $\tau(|N_{K/\mathbb Q}z|)^d$. There are at most $d$ prime ideals over each rational prime and none has exponent larger than the exponent of that prime in the absolute norm. The ordinary divisor count for an integer of log size $O(m)$ is $\exp(O(m/\log(2m)))$. Indeed primes below $\sqrt m$ contribute $O(\sqrt m\log(2m))$ to its logarithm, and all larger primes have total exponent $O(m/\log(2m))$. For each ideal, all factor values generating it have archimedean logarithms of absolute value $O_{K,\alpha,B}(m)$ because each is integral, nonzero and satisfies the embedding bound. Ratios of any two are units. Dirichlet's logarithmic unit lattice allows only $O_{K,\alpha,B}((1+m)^{r_1+r_2-1})$ such ratios, counting torsion in the implied constant. Raising the fiber bound to the fixed power $k$ and summing over products proves (2). [Related divisibility count for moving rational maps](ordinary-subset-sums-on-rational-graphs-and-plane-curves-at-a-fixed-unit.md#divisors-of-a-single-resultant)

Since reduction cannot increase a set size, the first estimate shows that $J_n S_x^{(r)}$ misses elements whenever $rH<\log2$, for all sufficiently large $p$. This proves the first inequality of (1). Also $\operatorname{ord}_p(x)\ge n$ eventually, since $|N_{K/\mathbb Q}(\alpha^j-1)|\le2^d e^{(n-1)H}<p$ for $1\le j<n$.

## Covering by eight summands

The limit defining $s$ exists by submultiplicativity of the native support. The native all-width support estimate and the box upper bound imply

~~~math
                          (1-e^{-2H})/2\le s\le H.                     \tag{3}
~~~

Put $L=(\log2)/H$ and $R=(\log2)/s$. The number $L$ is not an integer. The expanding conjugates are closed under complex conjugation, so their product of moduli $M(\alpha)$ is their product up to sign and is an algebraic unit. A positive power of an algebraic unit cannot be 2. By (3),

~~~math
       0\le R-L\le(\log2)(1+\coth H-1/H)
           <\tfrac83\log2-1<0.85.                                     \tag{4}
~~~

The function in parentheses is increasing for $H>0$ since $\sinh H>H$, and the endpoint evaluation is at $H=\log2$. In particular $r=\lfloor R\rfloor+1\le\lceil L\rceil+1$. [Native support estimate](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#the-relation-lattice-at-a-fixed-scale)

Split $r=k_1+k_2$ with $k_1=\lfloor r/2\rfloor$ and $k_2=\lceil r/2\rceil$. When $k_2<L$, take $A=S_x^{(k_1)}$ and $D=S_x^{(k_2)}$. Injectivity and (2) at $m=n$ give $|A||D|\ge\exp(rns-o_\alpha(n))>2p$ eventually, because $r>R$. The Glibichuk–Rudnev theorem gives $8AD=\mathbb F_p$ whenever $|A||D|\ge2p$. Here $AD=S_x^{(r)}$. [Glibichuk and Rudnev, *On additive properties of product sets in an arbitrary finite field*](https://research-information.bris.ac.uk/en/publications/on-additive-properties-of-product-sets-in-an-arbitrary-finite-fie/)

There is only one other case. For $L>2$ write $q=\lfloor L\rfloor\ge2$. Then $r\le q+2$ and $k_2\le\lceil(q+2)/2\rceil\le q<L$. For $1<L<2$ the case $r=2$ gives $k_2=1<L$, while $r=3$ gives $k_2=2>L$. In that case choose $(R-1)/2<t<L/2$, possible by (4), and take $A=S_x$ and $D=S_{\lfloor tn\rfloor}(x)^{(2)}$. The two-product set at this shorter width is injective by $2tH<\log2$. Now $|A||D|\ge\exp((1+2t)ns-o_\alpha(n))>2p$, and $AD\subseteq S_x^{(3)}$. This proves the middle bound of (1) in all cases. Padding with zeros proves the upper bound for larger additive budgets.

If $s=H$, then $R=L$ is nonintegral and (1) gives the exact value. For a Salem number $1<\beta<2$ one has $s=H=\log\beta$. The real endpoints have successive gaps at most one by induction, since the next translate starts at $\beta^j\le1+\sum_{i<j}\beta^i$. Thus there are at least $\beta^{n-1}$ points, giving equality with the embedding upper rate. For Lehmer's Salem number the polynomial $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ has its unique root above one in $(7/6,19/16)$. Indeed $6^{10}P(7/6)=-13481789$ and $16^{10}P(19/16)=330753263801$. As $(7/6)^5>2>(19/16)^4$, formula (1) gives exactly five. [Smyth, *Seventy Years of Salem*, §2](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=5)

In fact every fixed unit with Mahler measure between Lehmer's number and $2$ (excluding $2$) has $r_8(p,x)\le5$ at all sufficiently large scalar reductions. By (3) it suffices that $M(\alpha)>(1-2\log(2)/5)^{-1/2}=1.1762743192\ldots$. This cutoff is strictly below Lehmer's number. For an exact comparison take $q=29407/25000$. Substitution gives $P(q)<0$, so $q$ is below the unique real root above one. Direct integer arithmetic gives $5(1-q^{-2})/2>693148/10^6>\log2$. For the last inequality sum the first seven terms of $2\sum_{j\ge0}3^{-2j-1}/(2j+1)$ and bound the remainder by $2\cdot3^{-15}/(15(1-3^{-2}))$. Thus an eventual threshold of at least six would locate the fixed source strictly below the classical benchmark.

## Jointly prescribing exact thresholds at powers of one multiplier

If nontorsion units have arbitrarily small positive log measure, then **every prescribed integer $Q\ge1$** admits a fixed nontorsion unit $\beta$ such that at every sufficiently large scalar reduction $x$ of $\beta$,

~~~math
                    r_8(p,x^a)=Q/a+1\qquad(a\mid Q).                  \tag{5}
~~~

All these powers have order at least $n$. To prove this, start with a unit of sufficiently small positive log measure $H$ and replace it, preserving $H$, by a unit $\alpha$ whose distinct conjugates have nontorsion quotients. For completeness, partition the conjugates by root-of-unity quotient and take the product of the elements of each class. The classes have the same size by Galois transitivity. Their products form a single orbit, and two products with torsion quotient would make the corresponding original classes equal by taking that common class size into account. All moduli in a class agree, so the product of the exterior moduli of the class products is $e^H$. Distinct powers of the conjugates of the resulting unit never coincide at the same positive exponent. Consequently $\log M(\alpha^m)=mH$ for all $m\ge1$. [Class-product reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Choose $L=(\log2)/H>20Q(Q+1)$ and $m=\lfloor L/Q\rfloor$. For $\beta=\alpha^m$ the new ratio $L'=L/m$ satisfies $Q<L'<Q+1/10$, since $L$ cannot be integral and $0<L'-Q<Q/m$. For $a\mid Q$ the ratio of $\log2$ to $\log M(\beta^a)$ is $L'/a$, strictly between $Q/a$ and $Q/a+1/10$. In particular $0<\log M(\beta^a)<\log2$. By (4) its support-rate ratio is less than $Q/a+1$. Both extreme rounding operations in the first two bounds of (1) now give $Q/a+1$. The same argument gives (5) with any prescribed $J_n\ge8$ of subexponential growth.

Taking $Q=\operatorname{lcm}(1,\ldots,k)$ realizes every value $2,\ldots,k+1$ at the specified powers $x^{Q/j}$, $1\le j\le k$, on the same primes. Primes splitting the normal closure of the fixed source have positive relative density, so arbitrarily large such primes lie in any prescribed density-one set. Conversely a positive log-measure gap bounds (1) uniformly over fixed sources with $H<\log2$ at all sufficiently large primes for each source. Thus unbounded eventual thresholds of this kind are equivalent to a vanishing gap. Excluding even one prescribed joint pattern (5) on a density-one set for all eligible multipliers would prove a positive gap. The argument establishes no such exclusion.
