# One radical level for all units of bounded free content

Let $\beta$ be a nontorsion algebraic unit and $K=\mathbb Q(\beta)$. Its **free content** $m$ is the greatest common divisor of its coordinates in any basis of $\mathcal O_K^\times/\mu(K)$, where $\mu(K)$ is the group of roots of unity in $K$. For $r\ge2$, set $`l_r=\mathop{\mathrm{rad}}(r)`$ for odd $r$ and $`l_r=2\mathop{\mathrm{rad}}(r)`$ for even $r$. Here $`\mathop{\mathrm{rad}}(r)`$ is the product of the distinct prime divisors of $r$. Put

~~~math
 D_m=\prod_{r=2}^{m}l_r,\qquad D_1=1.
~~~

For every $j\ge1$ and every $\alpha^j=\beta$, set $b=\gcd(j,D_m)$ and $k=j/b$. Then

~~~math
 [\mathbb Q(\alpha):\mathbb Q(\alpha^k)]=k.                 \tag{1}
~~~

This bound applies simultaneously to all centers with free content at most $m$, since $D_r\mid D_m$ for $r\le m$. The degrees of their fields and the orders of their torsion groups are unrestricted. A bound for an individual center uses $m|\mu(K)|$ as the root level. [Root levels over the maximal abelian extension](../2026-12-14/one-finite-root-level-for-all-binary-sums-above-a-center.md)

## Descent through a reducible binomial

For a unit $u$ in its own number field $F=\mathbb Q(u)$, suppose $v^a=u$ with relative degree $d=[F(v):F]$. Write $m(u)$ and $m(v)$ for their respective free contents. Since $v$ is a root of unity times an $`m(v)`$th power of a unit of $F(v)$, the free coordinates of the relative norm $N(v)$ are all multiples of $m(v)$ in $F$. The identity $N(v)^a=u^d$ therefore gives

~~~math
                         a\,m(v)\mid d\,m(u).                \tag{2}
~~~

If $T^j-u$ is reducible over $F$, the Vahlen–Capelli criterion gives one of two smaller exponents $a\mid j$. Either $a$ is a prime and $u$ is an $`a`$th power in $F$, or $a=4$ and $u=-4z^4$ in $F$. In the prime case an $`a`$th root in $F$ is a unit, hence $a\mid m(u)$. In the exceptional case $-u=(2z^2)^2$, with $2z^2$ a unit, so $2\mid m(u)$. In both cases $a\mid l_{m(u)}$, and $T^a-u$ is reducible. At content one neither obstruction occurs. [Vahlen–Capelli criterion, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Starting with $u=\beta$ and the given root $\alpha$, take $v=\alpha^{j/a}$ and continue with remaining exponent $j/a$ over $F(v)=\mathbb Q(v)$. The reducibility of $T^a-u$ makes $d<a$ for every choice of $v$, so (2) gives $m(v)<m(u)$. The descent terminates at an irreducible remaining binomial. Its extracted exponents have product $a_0\mid D_m$, since each step uses a different content. They also satisfy $a_0\mid j$. At termination the degree from $\mathbb Q(\alpha^{j/a_0})$ to $\mathbb Q(\alpha)$ is exactly $j/a_0$. Inserting $\mathbb Q(\alpha^{j/b})$ between them splits this tower into steps of degree at most $b/a_0$ and $j/b$. Their product is $j/a_0$, forcing both upper bounds to be equalities. This proves (1).

## A bound on the number of rates

Let $Y_t(z)$ count the distinct subset sums of $1,z,\ldots,z^{t-1}$ in characteristic zero, with $Y_0=1$, and put $s(z)=\lim_{t\to\infty}t^{-1}\ln Y_t(z)$. The limit exists by subadditivity. For $\gamma=\alpha^k$, write $t=kv+h$, $0\le h<k$. By (1) the powers $1,\alpha,\ldots,\alpha^{k-1}$ are linearly independent over $\mathbb Q(\gamma)$. Sorting positions by their residue modulo $k$ gives

~~~math
 Y_t(\alpha)=Y_v(\gamma)^{k-h}Y_{v+1}(\gamma)^h,\qquad
 s(\alpha)=s(\gamma).
~~~

Thus the possible rates are exactly those from the roots of $T^b-\beta$ with $b\mid D_m$. At a given $b$, each irreducible factor over $K$ has degree a multiple of $b/\gcd(b,m)$ by (2). Conjugate roots give identical counts, so the number of distinct rates per center is at most

~~~math
                  \sum_{b\mid D_m}\gcd(b,m).
~~~

In particular there is only one rate for a primitive free class. If only the upper bound $m\le m_0$ is prescribed, $m_0\tau(D_{m_0})$ bounds the number for each center. For $M(\beta)<2$ the same bound counts the possible prime-field accumulation rates above that fixed center at powers $j=o(\lceil\log_2p\rceil)$ by the finite-rate transfer theorem. The numerical values of those rates can depend on the center. [Prime-field transfer and realization](the-finite-set-of-prime-field-growth-rates-above-one-algebraic-unit.md)

### Infinitely many distinct values at content one and coefficient length five

For every odd $d\ge3$ put $f_d(T)=T^d(T-2)+T-1$. On $|z|=1$ one has $`|z-2|^2-|z-1|^2=3-2\mathop{\mathrm{Re}}z>0`$. By Rouché's theorem $f_d$ has $d$ roots strictly inside the unit circle. Its remaining root $\beta_d$ lies in $(1,2)$ by the values at the endpoints. The polynomial is irreducible: in any nontrivial monic factorization a factor supported on the inner roots would have nonzero integer constant term of modulus below one. The $\beta_d$ increase strictly with $d$ and tend to two, since $f_{d+2}(\beta_d)=-(\beta_d-1)(\beta_d^2-1)<0$ and $2-\beta_d=(\beta_d-1)/\beta_d^d$.

The field of $\beta_d$ is real in the given embedding. If $\beta_d=\pm u^m$ there, choose the sign of $u$ to get $u>1$. Its other conjugates have modulus less than one, and it generates the same field because $\beta_d=\pm u^m$. Its degree is even and at least four. Its minimal polynomial is nonreciprocal, since inversion would pair each inner root with a different outer root. Smyth's bound gives $u\ge\theta$, where $\theta$ is the real root of $T^3-T-1$. Since $\theta^3>2$, one has $m\le2$. Also $N(\beta_d)=-1$, whereas $N(\pm u^2)>0$ in even degree, so the free content is one. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Here $s(\beta_d)=\ln\beta_d$. For any real $1<\beta<2$, consecutive ordered sums in its width-$`t`$ binary support differ by at most one. Indeed appending the next digit takes the union of that support and its translate by $\beta^t$, and $\beta^t\le1+\sum_{i<t}\beta^i$ makes the induction work. Thus $Y_t(\beta)\ge 1+\sum_{i<t}\beta^i$. For $\beta=\beta_d$, any nonzero difference at $\beta$ has absolute integral norm at least one. Its value at each other conjugate $z$ has modulus at most $(1-|z|)^{-1}$, giving a positive lower bound on the real spacing independent of $t$. Hence $Y_t(\beta_d)\ll_d\beta_d^t$ as well. These infinitely many rates, each realized at prime-field reductions of its center, preclude a common finite set of numerical values even in this restricted family.

## A uniform exponential bound at every prime for sparse centers

Fix $A>0$, an integer $s\ge2$ and an integer $m_0\ge1$. At $n=\lceil\log_2p\rceil$, let $f$ range over the monic minimal polynomials of nontorsion algebraic units $\beta$ satisfying

~~~math
 M(\beta)<2,\qquad m(\beta)\le m_0,\qquad
 |\mathop{\mathrm{supp}}f|\le s.
~~~

At every sufficiently large prime, every $x\in\mathbb F_p^\times$ and $j\ge1$ with $f(x^j)=0\bmod p$ and $j\deg f\le A n$ satisfy

~~~math
 \max_y\Pr\!\left(\sum_{i=0}^{n-1}\epsilon_i x^i=y\right)
       \le e^{-c(A,s,m_0)n}
~~~

for a positive constant and independent fair binary digits $\epsilon_i$. In particular the ordinary support has at least $e^{c(A,s,m_0)n}$ elements. Both the degree and the center may vary with the prime.

For the proof, the fixed-term Mahler gap gives $\ln M(\beta)\ge\eta_s>0$, and the coefficient bound for an $s$-term polynomial gives $`\|f\|_1\le s\,2^{s-2}M(\beta)<s\,2^{s-1}`$. At any $\alpha^j=\beta$ put $d'=[K(\alpha):K]$. Heights under powering give $\ln M(\alpha)=(d'/j)\ln M(\beta)$. By (2), $d'/j\ge 1/m_0$, so $\ln M(\alpha)\ge\eta_s/m_0$ for every radical, uniformly. [Dobrowolski and Smyth, Theorems 1 and 2](https://www.maths.ed.ac.uk/~chris/papers/Dobrowolski_Smyth_revision_submit0816.pdf)

If the asserted finite-field bound fails, take a sequence with negative log largest atom $o(n)$. The all-prime inverse theorem supplies a monic irreducible unit polynomial $Q$ with $Q(x)=0\bmod p$, $\deg Q=o(n)$ and $\ln M(Q)=o(1)$. If $`\mathop{\mathrm{Res}}(Q,f(T^j))\ne0`$, it is an integer divisible by $p$, whereas its logarithmic absolute value is at most

~~~math
 (\deg Q)\ln\|f\|_1+j(\deg f)\ln M(Q)=o(n).
~~~

Since $\ln p\sim n\ln2$, this forces $Q\mid f(T^j)$ over the rationals. A root of $Q$ is then a $`j`$th root of a conjugate of $\beta$, contradicting the uniform lower bound for its logarithmic measure. This proves the prime-field assertion without an order hypothesis. The argument does not give a positive rate for centers of unbounded sparsity and free content. [All-order inverse estimate, equation (3)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)
