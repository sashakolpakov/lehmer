# The pole energy above the binary width at primorial orders

Let $n$ run through the primorials and consider primes $2^{n-1}<p<2^n$ with $p\equiv1\pmod{2n}$. Write $Q=\ln p$, $s=\ln\ln n$ and $\beta=e^{-\gamma}/\ln2$. For each $x$ of order $n$ let $Y_m$ be the number of binary subset sums of $1,x,\ldots,x^{m-1}$. Fix $0<\delta<1$, put $c_m=(\delta Q-\ln Y_m)_+$, and let

~~~math
             r_h=\sum_{h\mid m}\frac{c_m}{m},\qquad
             E=\sum_{h>n}\varphi(h)r_h^2 .
~~~

Here $r_h$ is the radial residue at a primitive $h$th root of the rational correction to the divisor Lambert series. On the retained progression primes of the primorial support theorem, uniformly in the prime and over all its order-$n$ generators,

~~~math
         \frac{E}{Q^2s^3}\longrightarrow
         \frac{3\beta^2}{10\pi^2}
               \left(\frac{\delta}{\beta}-\frac12\right)_+^{\!5}.
         \tag{1}
~~~

The retained primes have relative proportion tending to one within the displayed progression and interval. When $\delta<\beta/2$, one has the stronger $E/Q^2=O_\delta(1)$. At $\delta=\beta/2$, (1) gives $E/Q^2=o(s^3)$. [Eisenstein period and squared pole mass](the-eisenstein-period-and-the-pole-mass-of-ordinary-cyclic-subset-sums.md#the-pole-mass-from-large-denominators) · [Support profile and retained prime sets](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md#transferring-the-positive-counts-to-primes)

## The residue at a moving order

Put $L=(\delta/\beta-1/2)_+$ and

~~~math
         f_n(u)=c_{\lfloor n e^{su}\rfloor}/Q,\qquad
         f(u)=\beta(L-u)_+,\qquad u\ge0 .
~~~

For each fixed $u>0$, the support theorem gives $\ln Y_{\lfloor ne^{su}\rfloor}/Q\to\min(1,\beta(1/2+u))$. Its positive rational exponents suffice: sandwich this width between the full-period widths at two neighboring rational exponents, and use continuity of the limit. The function $f_n$ is nonincreasing and lies between zero and $\delta$. For fixed $H>L$ the limiting support exponent at $H$ strictly exceeds $\delta$, so $f_n$ is zero on $[H,\infty)$ for large $n$. All statements hold uniformly on the retained primes and their generators. On every $[\varepsilon,H]$ monotonicity and a finite grid give uniform convergence to the continuous $f$. The interval $[0,\varepsilon]$ contributes at most $2\delta\varepsilon$ to the integral of the absolute difference. Hence $\|f_n-f\|_1=o(1)$ uniformly, without requiring a support asymptotic at $u=0$.

For any integer $h>n$, let $u_h=\ln(h/n)/s$. The function $v\mapsto f_n(u_h+\ln v/s)/v$ is nonnegative and decreasing on $[1,\infty)$. Its sum over the positive integers differs from its integral by at most $\delta$. The substitution $u=u_h+\ln v/s$ and the preceding $L^1$ bound therefore give

~~~math
     \frac{h r_h}{Qs}
       =\int_{u_h}^\infty f_n(u)\,du+O(\delta/s)
       =\frac\beta2(L-u_h)_+^2+o(1),
       \tag{2}
~~~

uniformly in $h$, the prime and the generator.

## Summing the squared residues

The estimate $\sum_{h\le t}\varphi(h)/h^2=(6/\pi^2)\ln t+O(1)$ follows by inserting $\varphi(h)/h=\sum_{d\mid h}\mu(d)/d$ and summing the harmonic series. Thus on $0\le v<w\le H$ the weights $\varphi(h)/(s h^2)$ with $v<u_h\le w$ sum to $(6/\pi^2)(w-v)+O(1/s)$. They integrate every fixed continuous function on $[0,H]$ against $(6/\pi^2)\,du$ in the limit. Since $r_h=0$ for $u_h\ge H$, squaring (2) yields

~~~math
          \lim\frac{E}{Q^2s^3}
           =\frac6{\pi^2}\int_0^L \frac{\beta^2}{4}(L-u)^4\,du
           =\frac{3\beta^2 L^5}{10\pi^2}.
~~~

For fixed $\delta<\beta/2$, the fixed-digit part of the support theorem puts the first width with $Y_m\ge p^\delta$ below $K_\delta n$ for a constant $K_\delta>1$. Each $h>n$ then satisfies $r_h\le (\delta Q/h)(1+\ln K_\delta)$, with contributions only for $h<K_\delta n$. Summing $\varphi(h)/h^2$ across this bounded ratio gives the stated $O_\delta(Q^2)$ estimate.
