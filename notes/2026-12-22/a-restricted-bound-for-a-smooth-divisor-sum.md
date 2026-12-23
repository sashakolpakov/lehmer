# A restricted bound for a smooth divisor sum

Take an integer $N\ge1$, any real $Q\ge2$, and put $J=\ln Q$, $L=\ln\ln(10N)$. Let $`E\subseteq\{1,\ldots,N\}`$ with $`|E|\le Q^B`$ for fixed $B>0$. There is a single smooth cutoff $0\le\psi\le1$ equal to one on $[0,1/2]$ and zero on $[1,\infty)$ for which the following holds. Write $`\psi_Q(u)=\psi(\ln u/J)`$, equal to one for $1\le u\le\sqrt Q$ and zero for $u\ge Q$. For $n\in E$ and $1\le t\le N$ set

~~~math
       T_{n,t}=
       \begin{cases}
        \displaystyle\sqrt{\frac tn}
             \sum_{r\mid n/t}\mu(r)\psi_Q\left(\frac{n/t}{r}\right),
                                           &t\mid n,
                   \\ 0,                      &t\nmid n,
       \end{cases}
~~~

where $\mu$ is the Möbius function.

**Theorem.** Even with entrywise absolute values,

~~~math
       \boxed{\displaystyle
          \big\|(|T_{n,t}|)\big\|_{\ell^2([1,N])\to\ell^2(E)}
                                    \ll_B L^2 .}                     \tag{1}
~~~

The cutoff is independent of $N,Q,E,B$. The proof uses an $\ell^r$ to $\ell^{r'}$ estimate on each prime coordinate, with $r$ slightly below two. The restriction on the number of rows enters only at the last step.

## The positive matrix from Fourier inversion

Use the convolution of $`\mathbf1_{[-1,3/4]}`$ with the law of a sum of independent uniform variables on $[-c j^{-4/3},c j^{-4/3}]$, $j\ge1$, choosing $c$ so the radii sum to $1/8$. This gives the cutoff $\psi$ with Fourier transform bounded by $`C\exp(-c'|u|^{3/4})`$ for the inversion kernel $e^{iux}$. Indeed the first $`\lfloor(c|u|/2)^{3/4}\rfloor`$ factors in the product of characteristic functions are bounded by $1/2$. Fourier inversion gives smoothness.

For each real $u$ put $`V=1+|u|`$ and

~~~math
          \xi_p=\min(2,V\ln p/J),\qquad
          A_{n,t}=\mathbf1_{t\mid n}\sqrt{t/n}\prod_{p\mid n/t}\xi_p ,
~~~

using zero in the nondivisible case. Here and below $p$ denotes a prime. In the Fourier integral the divisor sum at $m=n/t$ gives $`m^{iu/J}\prod_{p\mid m}(1-p^{-iu/J})`$. Thus (1) follows by integration if

~~~math
                        \|A\|_{2\to2}\ll L^2\exp(C_B V^{2/3}) .       \tag{2}
~~~

In fact $A$ dominates the absolute values at each frequency, so the integral of these nonnegative matrices against $`|\widehat\psi(u)|\,du/(2\pi)`$ dominates the matrix in (1) entry by entry.

For a prime $p\le N$ define the matrix on possible exponents $0,\ldots,\lfloor\ln N/\ln p\rfloor$ by

~~~math
              K_p(i,i)=1,\qquad
              K_p(i,j)=3\xi_p p^{-|i-j|/2}\quad (i\ne j).
~~~

Index integers by their vectors of prime exponents and put $`K=\bigotimes_{p\le N}K_p`$ on the full product of these finite ranges. We have the entrywise comparison

~~~math
                      (AA^*)_{n,n'}\ll L^4 K(n,n') .                 \tag{3}
~~~

Indeed the sum over common divisors factors over primes. At equal positive exponents the local factor is at most $`1+\xi_p^2/(p-1)`$ and at two zero exponents it is one. At unequal exponents it is at most $`p^{-|i-j|/2}(\xi_p+\xi_p^2/(p-1))`$. The product of the extra factors is bounded by

~~~math
                   \prod_{p\mid n}\left(1+\frac4{p-1}\right)\ll L^4 .
~~~

For clarity, $`\sum_{p\le x}(\ln p)/p\ll\ln x`$ for $x\ge2$ by counting multiples of each prime and using $\lfloor x/p\rfloor\ge x/(2p)$. Hence $`\sum_{p\le x}1/p\le\ln\ln x+O(1)`$ by replacing $1/p$ with $p^{-1-1/\ln x}$ at bounded total cost and using $\ln\zeta(1+1/\ln x)\le\ln(1+\ln x)$. Apply this through $x=(\ln(10N))^2$. Larger primes in the product contribute a bounded factor since there are $O(\ln(10N))$ prime divisors.

## One prime coordinate

Take $\delta=\min(1/2,V^{2/3}/J)$, $r=2-\delta$ and $r'=r/(r-1)$. The off-diagonal part of $`K_p`$ has row sums and operator norm on $\ell^2$ at most $`h_p=6\xi_p/(\sqrt p-1)`$. In particular $`\|K_p\|_{r\to r'}\le1+h_p`$ by the inclusions of these finite sequence spaces. We claim that for an absolute sufficiently small $`c_1>0`$,

~~~math
        p^{1/8} h_p\le c_1\delta
          \quad\Longrightarrow\quad
        \|K_p\|_{r\to r'}\le
                      \exp\left(\frac{C h_p^2}{\delta\ln p}\right).    \tag{4}
~~~

Under this condition $`K_p`$ is positive semidefinite by the norm bound. Cauchy–Schwarz for its quadratic form and duality reduce (4) to a bound on $`\langle x,K_p x\rangle/\|x\|_r^2`$ with $`\|x\|_2=1`$. Set $`a=1-\max_i|x_i|^2`$. Splitting off a largest coordinate, the diagonal of $`K_p-I`$ vanishes, so the numerator is at most $`1+3h_p\sqrt a`$. For $`u_i=|x_i|^2`$ we have

~~~math
      \|x\|_r^2=\left(\sum_i u_i^{1-\delta/2}\right)^{2/r}
        \ge 1+\frac\delta2\sum_i u_i\ln(1/u_i)
        \ge 1+\frac\delta2\max(a,a\ln(1/a)) .
~~~

Use the bound $`u_i\le1-a`$ for all indices and $`u_i\le a`$ away from the largest coordinate. At $a=0$ take the continuous convention. For $a\ge p^{-1/4}$ the $\delta a/2$ term absorbs the entire increase of the numerator. Otherwise the increase of the denominator is at least $\delta a\ln p/8$. Maximizing $`3h_p\sqrt a-\delta a\ln p/8`$ proves (4).

## Tensor product and restriction

For the primes in (4),

~~~math
      \sum_p\frac{h_p^2}{\delta\ln p}
          \ll \frac1\delta\sum_p\frac{\min(2,V\ln p/J)^2}{p\ln p}
          \ll \frac1\delta\min(1,V/J)\ll V^{1/3} .
~~~

For the middle estimate split $\ln p$ at $J/V$. Below the split use $`\sum_{p\le x}(\ln p)/p\ll\ln x`$, and above it sum the resulting bounds over dyadic ranges of $\ln p$. The full sum with numerator four is bounded by the same argument.

When $\delta=1/2$ only a bounded set of primes can fail (4). Otherwise a failing prime satisfies $p^{3/8}/\ln p\ll V/(\delta J)=V^{1/3}$, whence $p\ll V^{4/3}$ since $\ln p\ll p^{1/8}$. Therefore the sum of $`h_p`$ over all failing primes is $O(V^{2/3})$ by summing $O(p^{-1/2})$ even over integers.

The norm $`\|K\|_{r\to r'}`$ is at most the product of the individual norms. For two factors, apply the second matrix in its coordinate, interchange the order of the mixed norms by Minkowski's inequality

~~~math
        \|g\|_{\ell^{r'}_y(\ell^r_x)}
                   \le \|g\|_{\ell^r_x(\ell^{r'}_y)},
~~~

then apply the first matrix in its coordinate. Iteration proves the assertion. Hence $`\|K\|_{r\to r'}\le\exp(C V^{2/3})`$.

Extend a vector $f$ on $E$ by zero to the full product. By (3) and Hölder's inequality,

~~~math
         \|A^* f\|_2^2
             \ll L^4\exp(C V^{2/3})\|f\|_r^2
             \le L^4\exp(C V^{2/3})|E|^{2/r-1}\|f\|_2^2 .
~~~

The extra factor is at most $\exp(B J\delta)\le\exp(B V^{2/3})$. This proves (2), giving (1) since $3/4>2/3$.

## Two variants

**Large $Q$.** For each fixed $`c_2>0`$, if $`J\ge c_2 L`$ then

~~~math
                   \boxed{\displaystyle
                     \big\|(|T_{n,t}|)\big\|_{2\to2}\ll_{B,c_2}1 .} \tag{5}
~~~

In (3), keep $`\xi_p^2`$ instead of four in the extra factors. The primes above $(\ln(10N))^2$ still cost a bounded factor. For smaller primes sum $`\xi_p^2/p`$ over $\ln p\le 2L$. Up to $\ln p\le J/V$, use $`\xi_p^2\le 2V\ln p/J`$ and the elementary prime bound above, at bounded cost. Above that split each dyadic interval of $\ln p$ costs $O(1)$ and there are $`O_{c_2}(1+\ln V)`$ such intervals. Thus $L^4$ in (3) may be replaced by a polynomial in $V$ with constants depending only on $`c_2`$. This is harmless in the Fourier integral.

**Möbius inversion without a cutoff.** For any nonempty $E\subseteq[1,N]$ put $`S_{n,t}=\sqrt{t/n}\,\mu(n/t)`$ for $n\in E$, $t\mid n$, and zero elsewhere. Then

~~~math
           \boxed{\displaystyle
                \big\|(|S_{n,t}|)\big\|_{2\to2}
                    \ll L^{1/2}\exp\left(C(\ln(2|E|))^{2/3}\right).} \tag{6}
~~~

Indeed we may majorize the absolute Möbius coefficients by one, using $A$ with every $`\xi_p=1`$. In (3) the extra factors now have product $O(L)$ by the same prime sum. Put $`W=\ln(2|E|)`$ and use $\delta=\min(1/2,W^{-1/3})$. The primes satisfying the condition in (4) contribute $O(1/\delta)$ to the log norm since $`\sum_p 1/(p\ln p)<\infty`$. Every other prime satisfies $p\ll\delta^{-8/3}$ and their total cost in the log norm is $O(\delta^{-4/3})$. Finally $`\ln(|E|^{2/r-1})\le\delta W`$. These three contributions are $O(W^{2/3})$, proving (6).
