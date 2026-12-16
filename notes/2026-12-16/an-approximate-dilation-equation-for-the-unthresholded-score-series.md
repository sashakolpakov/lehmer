# An approximate dilation equation for the unthresholded score series

For a nontorsion algebraic unit with minimal polynomial $U$, let $U^{[n]}$ raise its roots to the $n$th power with multiplicities. Put

~~~math
       G_n=\min_U 2^{\deg U}\|U^{[n]}\|_1,
       \qquad F(q)=\sum_{n\ge1}G_nq^n,
       \qquad M_*=\inf_U M(U).
~~~

Here the norm sums the absolute coefficients. Write $\tau=1.1762808\ldots$ for the Mahler measure of the degree-ten benchmark.

Fix an integer $\ell\ge2$ and a polynomial $P(X,Y)$ over $\mathbb C$ of positive degree in $X$, with leading coefficient $a(Y)$. Suppose that for some constants $C>0$ and $0\le b<1$, the defect satisfies

~~~math
        \left|[q^n]P\bigl(F(q),F(q^\ell)\bigr)\right|
                   \le \exp(C n^b)
        \qquad\text{for all sufficiently large }n .
        \tag{1}
~~~

Then $a$ has a positive real root. If $B$ is its largest positive real root, one has

~~~math
           \left(1+\frac{12}{B}\right)^{1/\ell}
                  \le M_* < \tau .
           \tag{2}
~~~

In particular a monic polynomial in $X$ cannot satisfy (1), even with this error allowance. For $\ell=2$, every candidate must have a positive leading-coefficient root greater than $12/(\tau^2-1)=31.2796\ldots$. Equation (1) would prove both a positive gap and the existence of a unit strictly below the benchmark. A polynomial satisfying it for the unrestricted scores is unknown.

## Why the radius lies strictly between the two endpoints

The radius of $F$ is $R=1/M_*$. Jensen's bound gives $G_n\ge4M_*^n$, since a nontorsion unit has degree at least two. Also $G_n\ge12$: the integral monic unit polynomial $U^{[n]}$ has coefficient one-norm at least three, since at norm two its roots would all be roots of unity. The unconditional lower bound at large $n$ is

~~~math
             \ln G_n\gg n\left(\frac{\ln\ln n}{\ln n}\right)^3 .
             \tag{3}
~~~

Indeed comparison with the fixed benchmark bounds any winning degree by $O(n)$, and Voutier's measure bound applies uniformly in this degree range, using finiteness at bounded degree. [Radius and degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation) · [Voutier's theorem](https://arxiv.org/abs/1211.3110)

Suppose $R=1$, let $E=P(F(q),F(q^\ell))$, and put $h(t)=\ln(2+F(e^{-t}))$. By (1), $\ln(2+|E(e^{-t})|)=O(t^{-u})$ as $t\downarrow0$ for any $u>\max(0,b/(1-b))$. This follows by bounding $Cn^b-tn/2$ by $O(1+t^{-b/(1-b)})$ and summing $e^{-tn/2}$. Since $Y=F(e^{-\ell t})\to+\infty$, for large $Y$ all ratios of the polynomial coefficients of $P$ to $a(Y)$ grow at most polynomially in $Y$, and $1/|a(Y)|$ stays bounded. Apply the polynomial root bound in $X$ to $P(X,Y)-E(e^{-t})$. For fixed $D\ge1$ and all small $t$ this gives

~~~math
                    h(t)\le D h(\ell t)+O(t^{-u}).
~~~

Taking any $v>\max(u,\log_\ell D)$ and iterating up to a fixed compact interval of positive $t$ gives $h(t)=O(t^{-v})$ by a geometric sum. Positivity gives $G_n\le e^{nt}F(e^{-t})$. At $t=n^{-1/(v+1)}$ this contradicts (3). Thus $R<1$.

By (1) the defect is analytic at every point of $|q|=R$, and $F(q^\ell)$ is analytic on the larger disk $|q|<R^{1/\ell}$. Along the positive radius $F(r)\to+\infty$ as $r\uparrow R$, since $G_nR^n\ge4$. Divide the defect by $F(r)^{\deg_X P}$ and take the limit. It follows that $a(F(R^\ell))=0$. Since $F(s)\ge12s/(1-s)$ for $0<s<R$, this gives the lower bound in (2).

If $M_*=\tau$, the unrestricted scores agree eventually with the benchmark scores. Their series has infinitely many distinct points on $|q|=R$ at which its modulus tends to infinity radially. At each point $z$ the same division gives $a(F(z^\ell))=0$. The analytic function $q\mapsto a(F(q^\ell))$ has only finitely many zeros on this interior compact circle: $F$ is nonconstant and $a$ is a nonzero polynomial. This contradiction proves $M_*<\tau$. [Benchmark comparison and the nonzero radial limits](../2026-12-15/infinitely-many-radial-singularities-of-the-benchmark-graeffe-series.md#abel-limits-and-consequences-for-the-unrestricted-series)

## Laurent normalizations

For $Z(q)=c q^j F(q)+L(q)$ with $c\ne0$, $j\in\mathbb Z$ and $L$ a fixed Laurent polynomial, the same bound on the positive-index coefficients of $P(Z(q),Z(q^\ell))$ still implies $1<M_*<\tau$. At radius one, $|Z(e^{-t})|/F(e^{-t})\to |c|$ so the iteration applies. On the interior convergence circle the multiplier is everywhere nonzero, and the finite Laurent parts stay bounded. Hence $a(Z(R^\ell))=0$ and the benchmark's infinitely many radial divergences again rule out equality with $\tau$. In particular the monic obstruction survives these normalizations.

The positive-root formula (2) uses the raw normalization. For a general $Z$ let $B_0$ be the largest modulus of a root of $a$, let $I=[\tau^{-\ell},1]$, and put

~~~math
        B' = \frac{B_0+\max_{s\in I}|L(s)|}
                        {\min_{s\in I}|c|s^j}.
~~~

Because $R^\ell\in I$, one has $0<F(R^\ell)\le B'$; thus (2) holds with $B'$ in place of $B$. This scope includes adding a finite principal part and shifting the index. A multiplier vanishing on the convergence circle can cancel a divergence and requires a separate check.
