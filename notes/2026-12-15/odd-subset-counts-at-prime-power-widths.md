# Odd subset counts at prime-power widths

For a nontorsion algebraic unit $\alpha$ write $Y_a$ for the number of distinct sums of subsets of $1,\alpha,\ldots,\alpha^{a-1}$, $P$ for its minimal polynomial, $d=\deg P$ and $H=\log M(P)$. An odd count at just one width $a=3^h$ implies

~~~math
 H\ge\frac{\log 2}{3},\qquad
 Y_t\ge 2\exp\!\left(\frac{1-2^{-2/3}}{2}(t-1)\right)
 \quad(t\ge1).
~~~

The bounds are uniform in $d$ and $h$. An odd count at any power of two gives $H>(\log2)/4$. More generally each fixed prime-power width family has an explicit positive constant. These conclusions apply to the ordinary subset counts modulo a sufficiently large prime at the original width, where all signed relations of that width lift to one marked polynomial. [Finite-field transfer and the all-width estimate from measure](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

## Which widths have an odd count?

The map sending an endpoint to the total of all powers minus that endpoint is an involution. It has at most one fixed point. The count is odd exactly when the midpoint occurs, or equivalently when $P$ divides a word $\sum_{i=0}^{a-1}\sigma_i T^i$ with all $\sigma_i=\pm1$. Reducing this identity modulo two gives

~~~math
 (T+1)\bar P\ \mid\ T^a-1\quad\text{in }\mathbb F_2[T].
~~~

Thus the computable period $\tau$ of $T$ in the unit group modulo $(T+1)\bar P$ divides every width with an odd count. Let $r$ be the period modulo $\bar P$ itself. In the integral order $\mathbb Z[\alpha]$, both $\alpha^r-1$ and $\alpha^r+1$ belong to $2\mathbb Z[\alpha]$. Their nonzero product has absolute norm at least $4^d$. Bounding each conjugate of that product gives

~~~math
        4^d\le |N(\alpha^{2r}-1)|\le 2^d e^{2rH},
        \qquad H\ge\frac{d\log2}{2r}.                                  \tag{1}
~~~

If the set of positive widths with an odd count is nonempty, its indicator has a rational generating function. Indeed two signed words vanishing at $\alpha$ can be concatenated, so these widths, together with zero, form an additive submonoid of the nonnegative integers. Let $g$ be their gcd. After division by $g$, choose a positive member $m$. The residues of the monoid modulo $m$ form a subgroup, and gcd one makes it the entire group. Adding multiples of $m$ to a representative of each residue gives every sufficiently large integer. Before the division, the admissible widths therefore eventually coincide with the multiples of $g$. Their natural density is $1/g\le1/\tau\le2H/(d\log2)$ by (1) and $r\mid\tau\mid g$. The empty set has density zero.

For a width $a=3^h$ the geometric sum modulo two is squarefree. Its root orders are nontrivial powers of three, so the period $r$ is the largest of them, say $r=3^j$. One residue factor therefore has degree $\mathop{\rm ord}_r(2)=2r/3$. To verify the order, $4-1$ has 3-adic valuation one, and cubing a power of four increases the valuation of its difference from one by exactly one. Hence $d\ge2r/3$. Equation (1) gives the asserted bound on $H$, and $Y_t\ge 2\exp((t-1)(1-e^{-2H})/2)$ gives the growth bound. [All-width atom and shared-digit bounds](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

For a fixed odd prime $q$ put $u=\mathop{\rm ord}_q(2)$ and $b=v_q(2^u-1)$. At a width $q^h$ giving an odd count, the same argument gives $r=q^j$ for some $j\ge1$. The order is $u q^{\max(0,j-b)}$ since raising a number congruent to one modulo $q$ to the $`q`$th power adds one to the valuation of its difference from one, and raising to an exponent coprime to $q$ preserves this valuation. Thus $d/r\ge u/q^b$ and $H\ge u\log2/(2q^b)$. At a dyadic width giving an odd count one has $\bar P=(T+1)^d$, so $r=2^{\lceil\log_2d\rceil}<2d$ and (1) gives the stated dyadic bound.

## When a subset count has only one prime divisor

Suppose $P(T)=Q(T^e)$, $e>1$. If $e$ does not divide $a$ and $Y_a$ is a power of a prime, then $Y_a=2^a$. In particular at every prime width **all** such sources with single-prime support have the full exponential count. At $e=a$ the first $a$ powers are linearly independent over $\mathbb Q$. The result includes unbounded degrees and makes no restriction on $Q$. For odd counts alone, with arbitrarily many prime divisors, the possible widths are exactly $e$ times the odd-count widths for $Q$.

For the proof put $\gamma=\alpha^e$, $k=\lfloor a/e\rfloor$, $U=Y_k(\gamma)$ and $V=Y_{k+1}(\gamma)$, taking $Y_0=1$. The powers through $e-1$ are linearly independent over $\mathbb Q(\gamma)$ by irreducibility, so subdivision into residue classes gives

~~~math
        Y_a=U^m V^n,\qquad m=(k+1)e-a,\quad n=a-ke.
~~~

When $n=0$ this is exactly $U^e$. Suppose $n>0$ and $Y_a<2^a$. Then $k\ge1$ and $U<V<2U$. Adding a nonzero translate strictly enlarges the finite set of endpoints. Equality $V=2U$ would require two disjoint translates. If a shorter signed collision exists, shift its highest term to position $k$ to obtain a collision between these translates. If no shorter collision exists, $U=2^k$ and equality would give $Y_a=2^a$.

The two valuation vectors of $U,V$ are linearly independent over $\mathbb Q$. Dependence would make both counts powers of one integer at least two, contradicting $1<V/U<2$. At least one count is even, since the period $\tau\ge2$ at $\gamma$ cannot divide both consecutive widths. Some odd prime $p$ therefore gives

~~~math
 D_p=v_2(U)v_p(V)-v_2(V)v_p(U)\ne0.
~~~

Here $m,n>0$. Both $2$ and $p$ divide $Y_a$, proving the single-prime and odd-count assertions. Moreover the largest exponent $h$ for which $Y_a$ is an integer $`h`$th power divides $|D_p|\gcd(a,e)$. Indeed $h$ divides both coordinates of the two-by-two valuation matrix applied to $(m,n)$, so its adjugate gives divisibility of both $D_pm$ and $D_pn$. One has $\gcd(m,n)=\gcd(a,e)$ and $|D_p|\le k(k+1)\log2/\log p$, using $U\le2^k$ and $V\le2^{k+1}$.

On a segment of fixed $a,k$, increasing $e$ by one changes the count by the rational step $R=U^{k+1}/V^k$. **Every prime dividing $UV$ appears in this step**. If a prime $\ell\mid UV$ had $v_\ell(R)=0$, coprimality of $k,k+1$ would force $v_\ell(U)\ge k$ and $v_\ell(V)\ge k+1$. With the upper bounds on $U,V$ this would require $\ell=2$ and both counts full. Thus the long progressions forced by a slow source retain their full length even after removing the powers of any one prime from every term: at least one other prime valuation still changes at every step. At powers of three the odd counts themselves already obey the uniform growth bound above. A uniform positive exponent for the even counts with several prime divisors is still open. [Progressions forced by a slow source](../2026-12-14/perfect-powers-in-one-interval-of-ordinary-subset-counts.md)

For example take $e=3^j$, $j\ge1$, and $P(T)=T^{2e}-T^e-1$. Its reduction modulo two is the irreducible $\Phi_{3^{j+1}}$, so the substitution has full relative degree. The first two counts relevant to this segment are $U=4$ and $V=7$, since the positive root of $Q(T)=T^2-T-1$ satisfies $\gamma^2=\gamma+1$ and exactly two of its eight words coincide. Thus $Y_{2e+n}=4^{e-n}7^n$ for $0\le n\le e$, including $Y_{3e}=7^e$. At $n=2$ its maximal perfect-power exponent is two, whereas $\gcd(2e+2,e)=1$. Here $|D_7|=2$ is attained.
