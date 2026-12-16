# A finite Frobenius determinant bound for sparse residue relations

Fix a prime $\ell$, an integer $s\ge2$, and $0<\eta\le1$. Let $P\in\mathbb Z[T]$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$, $d=\deg P$ and $H=\ln M(P)$. Suppose a nonzero polynomial over $\mathbb F_\ell$ with at most $s$ nonzero coefficients and exponent span $L$ satisfies

~~~math
                      \deg\gcd(\bar P,F)\ge\eta d .
~~~

There is a **computable positive constant** $c(\ell,s,\eta)$ such that

~~~math
                             \frac{L}{d}H\ge c(\ell,s,\eta).             \tag{1}
~~~

The gcd counts multiplicity, including at ramified primes. A monomial factor of $F$ leaves the gcd unchanged, since the constant term of $P$ is a unit. Normalize the least exponent of $F$ to zero, so its degree is $L$. The hypotheses give $L\ge1$. The proof below supplies a finite rule for the constant. If $P$ has a real conjugate the rule simplifies to a closed lower bound.

## The fraction of the degree seen by the determinant

Lift the nonzero coefficients of $F$ to integers prime to $\ell$, retaining its exponent set $E$ and writing $F$ also for the lift. Let $a_1,\ldots,a_d$ be the roots of $P$ in $\overline{\mathbb Q}_\ell$ and normalize $v_\ell(\ell)=1$. Then

~~~math
             \sum_{\nu=1}^d \min(1,v_\ell(F(a_\nu)))
                              \ge \deg\gcd(\bar P,\bar F).              \tag{2}
~~~

Indeed the matrix of multiplication by $F$ on $\mathbb Z_\ell[T]/(P)$ has nullity $r=\deg\gcd(\bar P,\bar F)$ modulo $\ell$. Every minor of size $d-j$ is divisible by $\ell^{\max(0,r-j)}$ by Smith normal form. Thus every coefficient of $\det(\ell Z I-F)$, with $F$ denoting this matrix, is divisible by $\ell^r$. Its Gauss norm is the product of the Gauss norms of the factors $\ell Z-F(a_\nu)$, giving (2). This includes $F(a_\nu)=0$ with valuation $+\infty$.

Choose an even integer $t\ge2$ large enough that

~~~math
          \eta\, t\,2^{-s}\ln\ell\ge (s-1)\ln(t+1)+1.                 \tag{3}
~~~

Let $A_j=jE$ be the set of sums of $j$ not necessarily distinct elements of $E$, with $A_0=\{0\}$. Since $0,L\in E$, these sets increase with $j$. Write $N=|A_t|\le(t+1)^{s-1}$. For $u\in A_t$ let $j(u)$ be the largest $j$ such that $u\in jL+A_{t-j}$. These membership conditions are nested in $j$, so

~~~math
 W=\sum_{u\in A_t}j(u)=\sum_{j=1}^t |A_{t-j}|\ge 2^{-s}tN.             \tag{4}
~~~

In fact $|A_t|\le2^{s-1}|A_{t/2}|$. Write the multiplicity of each nonzero exponent as twice its integer half plus its parity. The halves select an element of $A_{t/2}$, and there are at most $2^{s-1}$ parity vectors.

## An algebraic integer with large local valuation

For an integer $h\ge0$ take the determinant

~~~math
        D_h=\det\big[\alpha^{\,u\ell^{h+i}}\big]_
                    {0\le i<N,\ u\in A_t}.
~~~

In the column indexed by $u$, replace the polynomial $T^u$ by
$T^{u-j(u)L}F(T)^{j(u)}$, evaluated at the same row arguments. Its leading exponent is $u$ and every exponent lies in $A_t$. The column transformation is triangular in increasing $u$, and its diagonal entries are $\ell$-adic units. Also $F(T^{\ell^k})\equiv F(T)^{\ell^k}\pmod{\ell}$ for every $k\ge0$. As each $a_\nu$ is integral, every entry of the transformed column has valuation at least $j(u)\min(1,v_\ell(F(a_\nu)))$ at that embedding. Consequently (2) implies for any nonzero $D_h$

~~~math
     \eta dW\ln\ell\ \le\ \ln|N_{\mathbb Q(\alpha)/\mathbb Q}D_h|
     \ \le\ \frac{dN}{2}\ln N+
         tL\,\ell^h\frac{\ell^N-1}{\ell-1}\,H .                       \tag{5}
~~~

The upper bound uses the original columns. At each complex embedding the norm of row $i$ is at most $\sqrt N\max(1,|\sigma\alpha|)^{tL\ell^{h+i}}$. Multiplying Hadamard's bounds over the embeddings gives (5). By (3) and (4), subtracting the first term on the right leaves at least $dN$. In particular

~~~math
                    (L/d)H\ge
               \frac{N(\ell-1)}{t\,\ell^h(\ell^N-1)}.                 \tag{6}
~~~

## A finite choice of the Frobenius iterate

For each possible $N$, use $N$ independent variables and put

~~~math
 B(X)=\det[X_j^{\,\ell^i}]_{0\le i<N,\ 1\le j\le N},\qquad
 B_k(X)=B(X_1^{\ell^k},\ldots,X_N^{\ell^k}).
~~~

Let $J_N$ be the first $j\ge1$ with $B_j\in(B_0,\ldots,B_{j-1})$ in $\mathbb Q[X_1,\ldots,X_N]$. The ascending chain condition gives a finite $J_N$, obtainable by successive polynomial ideal membership tests. Substituting $X_i^\ell$ into the first membership identity shows inductively that every later $B_k$ belongs to the same ideal. [Hilbert basis theorem](https://www.maths.usyd.edu.au/u/oyacobi/commalg/Lecture9.pdf)

Specialize the variables to the distinct powers $\alpha^u$ for $u\in A_t$. Some $D_h$ with $h<J_N$ is nonzero. Otherwise every $D_h$ would vanish. To exclude this choose a conjugate $\beta$ with $|\beta|>1$, which exists by Kronecker's theorem. In the univariate expansion $B((T^u)_{u\in A_t})$, the largest exponent occurs only once by the strict rearrangement inequality for the two lists $u$ and $\ell^i$. Thus the polynomial with these specialized monomials is nonzero, and its largest term dominates at $T=\beta^{\ell^h}$ for large $h$.

Taking the minimum of the right side of (6) for $2\le N\le(t+1)^{s-1}$ and $h=J_N-1$ gives one value of $c(\ell,s,\eta)$. The ideal calculations depend only on the parameters of the test. For a real positive conjugate one can instead use $h=0$. The $N$ positive real values $\beta^u$ are distinct. If the evaluation matrix were singular, a nonzero real polynomial supported on $\{1,\ell,\ldots,\ell^{N-1}\}$ could vanish at all $N$ values, contradicting Descartes' rule of signs. For a negative real conjugate and odd $\ell$, the signs can be factored out column by column. For $\ell=2$ take $h=1$ to make all arguments positive. In particular every real-conjugate case satisfies (1) with the explicit choice

~~~math
        c=\frac{\ell-1}{t\,\ell\,(\ell^{(t+1)^{s-1}}-1)}.
~~~

There is also a closed bound for arbitrary conjugates. Put $n_0=(t+1)^{s-1}$ and take
~~~math
 M=1+\left\lceil 2^{n_0}\exp\!\big(2(6n_0)^{3n_0}\big)\right\rceil .
~~~
Among the $M$ rows evaluating the $N$ monomials at $\alpha^{\ell^i}$, $0\le i<M$, there are $N$ independent rows. Otherwise take a nontrivial column relation with coefficients in $\mathbb Q(\alpha)$ and retain its nonzero terms. Fix one of them, indexed by $u_0$. In each row choose an inclusion-minimal vanishing subsum containing that term. It has no proper vanishing subsum, since deleting any such subsum missing $u_0$ would contradict minimality. Dividing by the negative of the distinguished term gives a nondegenerate linear equation in the cyclic group generated by the tuple $(\alpha^{u-u_0})_{u\ne u_0}$ for that subsum. Distinct rows give distinct solutions because $\alpha$ is nontorsion and the exponents are distinct. For each of fewer than $2^N$ supports, the rank-one bound of Evertse, Schlickewei and Schmidt gives at most $\exp(2(6n_0)^{3n_0})$ solutions, including the trivial one-variable bound. This contradicts the chosen number of rows. For the resulting minor the lower bound in (5) is unchanged, and the sum of its row exponents is at most $(\ell^M-1)/(\ell-1)$. Thus (1) holds for all inputs with $c=(\ell-1)/(t(\ell^M-1))$. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2)

## Consequence at the original multiplier

At a prime $p$, let $n=\lceil\log_2p\rceil$, $b=\lfloor\log_2 n\rfloor$, and $Y_j(x)$ count ordinary subset sums of the first $j$ powers of $x$. Assume $\operatorname{ord}_p(x)\ge n$ and $Y_b(x)\le e^{b/4}$. The short-prefix theorem supplies the unique nontorsion marked factor $P$ of a signed relation of width $b$ that vanishes at $x$. Moreover $\ln Y_n(x)\ge n(1-e^{-2H})/2$ at all sufficiently large $p$. Fix any $K>0$. If $\bar P$ at the auxiliary prime $\ell$ has the gcd in (1) with a word of span at most $Kd$, then

~~~math
                  Y_n(x)\ \ge\
           \exp\!\left(\frac{1-e^{-2c(\ell,s,\eta)/K}}{2}\,n\right).
~~~

This gives a uniform exponential lower bound at the original multiplier for every degree and every exponent pattern satisfying this finite residue test. For example, if the coefficient string of $\bar P$ has a bounded number of constant runs, multiplying by $1-T$ leaves a bounded number of nonzero coefficients and gives $\eta=1$. On a sequence violating the positive-gap conjecture, every fixed $\ell,s,K$ must have $\max_F\deg\gcd(\bar P,F)/d\to0$, where the maximum uses all nonzero residue words with at most $s$ terms of span at most $Kd$. The argument gives no uniform lower bound for this maximum. [Short-prefix theorem](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)

## Explicit binomial bounds and the two Thue–Morse prefixes

If $b\in\mathbb F_\ell^\times$, $L\ge1$ and $\deg\gcd(\bar P,T^L-b)\ge\eta d$, then

~~~math
 \frac{L}{d}H\ge
 \max_{j\ge0}\frac{(j+1)\eta\ln\ell-\ln2}{(\ell-1)\ell^j}.          \tag{7}
~~~

Indeed $T^L-b$ divides $T^{L(\ell-1)}-1$ modulo $\ell$, so (2) for the latter polynomial gives $\sum_a s_a\ge\eta d$, where $s_a=\min(1,v_\ell(a^{L(\ell-1)}-1))$. For an integral $z$ of nonnegative valuation the binomial expansion gives $v_\ell((1+z)^\ell-1)\ge v_\ell(z)+\min(1,v_\ell(z))$. Iteration gives $v_\ell(a^{L(\ell-1)\ell^j}-1)\ge(j+1)s_a$. The resulting norm is a nonzero integer because $\alpha$ is nontorsion. Its log magnitude is at most $d\ln2+L(\ell-1)\ell^jH$, proving (7).

Let $q=2^k$ with $k\ge1$. Over $\mathbb F_2$, write $D=\sum_{i<q}a_i T^i$ for the parity $a_i$ of the binary digit sum of $i$, and $C=1+T+\cdots+T^{q-1}$. Suppose $\bar P$ divides $D$ or $D+C$. For any $d\ge\kappa q$,

~~~math
                       H\ge\frac{5\kappa\ln2}{28}.                    \tag{8}
~~~

There are also two exclusions above the degree-ten benchmark $\tau=1.1762808\ldots$. For **odd** $k$ every such factor satisfies $M(P)>2^{1/4}>\tau$. For **even** $k$ and $d\ge5q/6$, every such factor satisfies $M(P)>11763/10000>\tau$.

To track multiplicities put $Y=1+T$, so $C=Y^{q-1}$. The prefix formula $D=C\sum_{i<k}(T/Y)^{2^i}$ shows that $D$ and $D+C$ have exact $Y$-multiplicity $q/2-1$, since $T/Y=1+1/Y$. The same formula gives $Y^3D(D+C)=(1+T^q)(T^q+T)$. After removing $Y^{q/2-1}$ from each prefix their product is $(T^q+T)/Y$, a squarefree polynomial prime to $Y$. Each residual prefix has degree at most $q/2$. Hence, writing $u=v_Y(\bar P)$ and $v=d-u$, one has $u\le q/2-1$, $v\le q/2$, and the residual factor of degree $v$ divides $T^{q-1}-1$ because $\bar P(0)=1$. [Thue–Morse prefix formula](a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md#automatic-coefficient-words-at-prime-power-widths)

Apply (7) at $L=q/2$, where $T^L-1=Y^{q/2}$, with $j=3$. Apply it also at $L=q-1$ with $j=2$ and gcd degree at least $v$. Putting $t=u/d$, these give

~~~math
    \frac{qH}{d\ln2}\ge
       \max\!\left\{\frac{4t-1}{4},\frac{2-3t}{4}\right\}
       \ge\frac5{28}.
~~~

In replacing $q-1$ by $q$ in the second inequality's denominator, a negative bound is automatic from $H>0$. The two affine expressions meet at $t=3/7$. This proves (8), in particular the bound $\kappa\ln2/8$.

For the odd case reverse all $q$ positions by the operation $G(T)\mapsto T^{q-1}G(T^{-1})$. This keeps any zero boundary digits in their specified positions under reversal. Since $q-1-i$ complements all $k$ bits of $i$, the two prefixes are interchanged when $k$ is odd. A reciprocal $P$ has reciprocal reduction with nonzero constant term, so its reduction divides the reversed prefix as well: the complementary factor is reversed within the remaining $q-d$ positions. Thus $\bar P$ divides $\gcd(D,D+C)=Y^{q/2-1}$ and $\bar P=Y^d$. With $L$ the least power of two at least $d$, (7) with $\eta=1,j=1$ gives $H\ge(d/L)(\ln2)/2>(\ln2)/4$. A nonreciprocal nontorsion unit has measure at least the plastic constant by Smyth's theorem, also greater than $2^{1/4}$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

At the prime two, a positive lower bound also follows from any fixed positive fraction of roots reducing to one, even when they occur with high multiplicity. Let $U>0$ denote the multiplicity of $T+1$ in $\bar P$, and put $j=\lfloor d/U\rfloor$ and $b=d/U-j$. Then
~~~math
                          H\ge\frac{\ln2}{2^j(1+b)} .
~~~
At each of the $U$ roots $a$ reducing to one, $v_2(a-1)\ge1/U$ by the local degree argument below. Choose a power of two $m$ with $U\le m<2U$ and put $t=m/U$. In repeated squaring up to exponent $m$ the preceding lower bounds are at most one, so $v_2(a^m-1)\ge t$. Each further squaring increases the guaranteed valuation by at least one. For $i=j,j+1$, the log magnitude of the nonzero norm of $\alpha^{2^i m}-1$ is therefore at least $U(t+i)\ln2$ and at most $d\ln2+2^imH$. These two bounds give
~~~math
 H\ge 2^{-j}\ln2\max\left\{1-b/t,\,\tfrac12(1+(1-b)/t)\right\}.
~~~
The two expressions cross at $t=1+b$, the first increasing and the second decreasing, which proves the claim. The bound is continuous and decreases as $d/U$ increases. A polynomial with at least half its residual roots at one thus has $M(P)\ge2^{1/4}>\tau$. In the odd-$k$ reciprocal case $U=d$ gives $M(P)\ge\sqrt2$.

For the even case write $m=q/2$. When $d\ge5q/6$, the inequalities on the two multiplicities give $m/2\le u\le m$ and $u\ge d-m$. There are exactly $u$ roots $a$ in $\overline{\mathbb Q}_2$ reducing to $1$, counted over all embeddings. At each such root $v_2(a-1)\ge1/u$. Indeed the entire irreducible local factor containing $a$ reduces to a power of $Y$, since all of its conjugates reduce to $1$. Its degree is at most $u$, hence so is the ramification index of $\mathbb Q_2(a)$. For $z=a-1$, iterate $v_2((1+z)^2-1)\ge\min(2v_2(z),1+v_2(z))$. Starting at $1/u$, the bound doubles through the power $m$, as $m/2\le u$. Thus $v_2(a^m-1)\ge m/u\ge1$. Squaring twice more gives $v_2(Z-1)\ge m/u+2$ at $Z=a^{4m}$.

Use $G(Z)=(1-Z)^{32}(1+Z)^8(5Z^2+6Z+5)$. At these $u$ roots the last factor has valuation four, as its expansion at $Z=1+y$ is $16+16y+5y^2$ and $v_2(y)\ge3$. Also $v_2(1+Z)\ge1$. Hence the norm of $G(\alpha^{4m})$ has valuation at least $32m+76u\ge76d-22q$. All roots of $G$ have complex modulus one, so vanishing would force every conjugate of $\alpha$ to have modulus one. Kronecker's theorem excludes this. This auxiliary polynomial uses the quadratic circle factor of Dubickas and Mossinghoff. [Auxiliary polynomials at partial residue periods](applying-auxiliary-polynomials-to-partial-residue-periods.md#the-dyadic-constant)

On the unit circle with $y=\sin^2(\arg Z/2)$ its modulus is $2^{42}y^{16}(1-y)^4|4-5y|$. The two interior maxima occur at $(165\pm\sqrt{345})/210$, in $(6972,6973)/10000$ and $(8741,8742)/10000$. Bounding the three factors on each interval by their respective maxima gives $\|G\|_\infty<60000000$. The maximum principle applied inside the disk and to the reversed polynomial outside bounds the log norm by $d\ln60000000+168mH$. Consequently,

~~~math
  84H\ge\big(76d/q-22\big)\ln2-(d/q)\ln60000000 .
~~~

The right side increases with $d/q$. At $d/q=5/6$ this gives $M(P)^{504}\ge 2^{248}/60000000^5>(11763/10000)^{504}$, the last inequality being the integer comparison $2^{248}10000^{504}>60000000^5\,11763^{504}$. The degree-ten benchmark polynomial has its unique real root above one between $11762/10000$ and $11763/10000$, as can be checked by its opposite signs at those rational endpoints. Also $2\cdot10000^4>11763^4$. [Benchmark polynomial and rational comparison](applying-auxiliary-polynomials-to-partial-residue-periods.md#the-dyadic-constant)

At the original prime and multiplier of the preceding section, apply these tests to the short-prefix marked factor $P$. If $\bar P$ divides either prefix and $d\ge\kappa q$, (8) gives $\ln Y_n(x)/n\ge(1-2^{-5\kappa/14})/2$. For odd $k$ this rate is strictly greater than $(1-1/\sqrt2)/2$ in every eligible degree. For even $k$ with $d\ge5q/6$ it is strictly greater than $(1-(10000/11763)^2)/2$. These bounds concern the original $n$ ordinary binary positions for every sufficiently large filtered prime.
