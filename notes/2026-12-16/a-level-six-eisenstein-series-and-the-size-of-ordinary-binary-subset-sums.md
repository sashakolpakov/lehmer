# A level-six Eisenstein series and the size of ordinary binary subset sums

For a prime $p$ and $x\in\mathbb F_p^\times$, let $Y_m(x)$ count the distinct residues represented by subset sums of $1,x,\ldots,x^{m-1}$. Write $n=\lceil\log_2p\rceil$ and $g_n=\ln Y_n(x)/n$. Consider the values of a generating function on the positive radius, for $t>0$,

~~~math
 H_{p,x}(t)=\frac1{n^2}\sum_{3\nmid m}\frac{\ln Y_m(x)}{e^{tm/n}+1},
 \qquad m\ge1.
~~~

At the single height $t=\ln2$ this satisfies, for every odd prime and every multiplier,

~~~math
                    g_n/10\ \le\ H_{p,x}(\ln2)\ \le\ 4g_n .             \tag{1}
~~~

There is an explicit upper limit for this observable. Suppose $p\to\infty$ and the multipliers admit a signed relation $2=\epsilon x^a+\delta x^b$, where $0<a<b=o(n)$, $\epsilon,\delta\in\{-1,1\}$, and the two summands are not both $1$ in the field. For every fixed $t>0$ one then has

~~~math
 H_{p,x}(t)=
 \frac{2\ln2}{3t^2}\left(\frac{\pi^2}{12}+\operatorname{Li}_2(-e^{-t})\right)
 +O_t\!\left(\frac{1+b\ln(2+n/b)}{n}\right).                          \tag{2}
~~~

The limit is strictly positive. The same asymptotic limit holds for any sequence with $\ln Y_n/n\to\ln2$, and attaining it at **one** fixed $t$ forces $\ln Y_n/n\to\ln2$. No hypothesis on the order is needed for these assertions.

## Why this kernel occurs

Write $q=e^{2\pi i z}$ and define $F_x(q)=\sum_{3\nmid m}(\ln Y_m)q^m/(1-q^m)$. At $q=e^{-t/n}$ one has the exact identity

~~~math
                n^2H_{p,x}(t)=F_x(q)-2F_x(q^2).
~~~

Indeed $v/(1-v)-2v^2/(1-v^2)=v/(1+v)$. This cancels the $1/u$ singularity of the Lambert kernel at $v=e^{-u}$, while keeping the resulting kernel strictly positive. If every new bit doubles the support, then $\ln Y_m=m\ln2$. For these weights the same difference, divided by $\ln2$ and with its constant supplied, is exactly

~~~math
     E_3(z)-2E_3(2z),\qquad E_3(z)=\frac{3E_2(3z)-E_2(z)}{24}.
~~~

This is a weight-two Eisenstein form on $\Gamma_0(6)$ with constant $-1/12$. In the finite group the bound $Y_m\le p$ takes effect around $m=n$ and accounts for the dilogarithm correction in (2). [Weight-two Eisenstein series and their dilates](https://wstein.org/books/modform/modform/eisenstein.html)

For the upper bound in (1), split the sum into $kn<m\le(k+1)n$ for $k\ge0$. Concatenating blocks gives $\ln Y_m\le(k+1)\ln Y_n$. The kernel is at most $2^{-k}$, and $\sum_{k\ge0}(k+1)2^{-k}=4$. For the lower bound retain $n\le m<2n$. At least $n/2$ of these indices are prime to three, $\ln Y_m\ge\ln Y_n$, and the kernel is at least $1/5$.

## The maximum and its deficit

Define $U_n(t)$ by replacing $\ln Y_m$ in $H_{p,x}(t)$ by $\ln2\min(m,n)$. Put $D=n\ln2-\ln Y_n$. At every $m$ the difference of the two weights is nonnegative and at most $D$. For $m\le n$ this follows by appending $n-m$ binary digits, and for $m\ge n$ it follows from monotonicity. The difference at $m=n$ is exactly $D$, and it changes by at most $\ln2$ in one step because $Y_m\le Y_{m+1}\le2Y_m$. Thus, for fixed $t>0$,

~~~math
  c_t\frac{(D-4\ln2)_+^2}{n^2}
       \ \le\ U_n(t)-H_{p,x}(t)\ \le\ C_t\frac Dn,                     \tag{3}
~~~

where $u_+=\max(u,0)$. Indeed the upper bound uses $\sum_{m\ge1} e^{-tm/n}\le n/t$. For $D\ge4\ln2$, use $n\le m\le n+\lfloor D/(2\ln2)\rfloor$. Each deficit is at least $D/2$, at least half of these indices are prime to three, and $m\le 3n/2$ keeps the kernel bounded below.

The full sum for $U_n$ and its subseries on multiples of three are Riemann sums for the same function $u\mapsto\min(u,1)/(e^{tu}+1)$. Its bounded total variation gives error $O_t(1/n)$ after normalization. Consequently

~~~math
 U_n(t)=\frac{2\ln2}{3}\int_0^\infty\frac{\min(u,1)}{e^{tu}+1}\,du
                +O_t(1/n).
~~~

Expanding in $e^{-tu}$ and integrating gives $\sum_{j\ge1}(-1)^{j-1}(1-e^{-jt})/(jt)^2$. The integrals of absolute values are summable. This evaluates the constant in (2) and proves by (3) the equivalence with nearly maximal growth. At a signed midpoint the maximum number of words in any fiber at width $n$ is at most $\exp(O(b\ln(2+n/b)))$. Dividing the $2^n$ words by that bound gives the required estimate for $D$. [All-prime midpoint theorem](nearly-full-binary-entropy-at-every-short-midpoint-of-powers.md)

For the finite-group growth conjecture only a positive lower bound in (1) is needed on its required set of primes and multipliers. Formula (2) provides one on the stated family. Establishing a positive bound on the remaining multipliers, or deriving it from a transformation law for their actual counts, remains open.
