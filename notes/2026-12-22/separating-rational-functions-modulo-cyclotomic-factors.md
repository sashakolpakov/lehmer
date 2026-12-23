# Separating rational functions modulo cyclotomic factors

## A finite distance bound

Let $A,B$ be coprime monic integer polynomials with constant coefficients $\pm1$. Put $h=\ln M(A)+\ln M(B)>0$. List their roots $`z_i`$ with multiplicity, with signs $`\sigma_i=1`$ for $A$ and $-1$ for $B$. Write $`\theta_i`$ for arguments in turns, and $`u_i=|\ln|z_i||`$. Take either of the following two sequences throughout,

~~~math
    v_n=\sum_i\sigma_i e^{2\pi\mathrm i n\theta_i}
    \qquad\text{or}\qquad
    v_n=\sum_i\sigma_i e^{-nu_i}e^{2\pi\mathrm i n\theta_i}.
~~~

Define $`t_n=\sum_i\sigma_i z_i^n`$, $`y_n=v_n/n`$, $`R_n=(t_n-v_n)/n`$. On a prefix of length $N$ use the full lattice

~~~math
       \Lambda_N=\left\{
          \left(\sum_{a\mid n}\lambda_{n/a}/a\right)_{n=1}^N
                    :\lambda_1,\ldots,\lambda_N\in\mathbb Z\right\}.
~~~

**Theorem.** There are absolute constants $`c,h_0>0`$ such that if $`0\lt h\le h_0`$, the first $N$ for which $`\|R_{\le N}\|_2\ge c/\sqrt h`$ exists. On that prefix,

~~~math
 \boxed{\displaystyle
     \min_{w\in\Lambda_N}\|y_{\le N}-w\|_2
            =\|R_{\le N}\|_2\in[c/\sqrt h,2c/\sqrt h].}             \tag{1}
~~~

The unique minimizer is $`(t_n/n)_{n=1}^N`$. In fact every other $w$ has squared distance at least the minimum squared distance plus $`\frac12\|w-(t_n/n)_{n=1}^N\|_2^2`$.

The lattice consists exactly of the normalized traces through $N$ of quotients of cyclotomic products. Indeed the factor $X^m-1$ contributes $m/n$ at $m\mid n$ and zero elsewhere. Conversely every cyclotomic polynomial is an integer product of such factors allowing negative exponents, by Möbius inversion. In particular there is **no degree cost or conductor restriction** on the correction in (1). The stopping index is unchanged by any of these corrections.

For either sequence one can bound the stopping index using just the uncancelled expanding roots. Put $`U=\max_i\ln |z_i|`$ and let $w$ be any root of modulus $e^U$ on one side of the quotient. Let $D$ be the other polynomial, and put

~~~math
    C_D(T)=\prod_{\substack{D(z)=0\\ |z|>1}}
                      \frac{1-zT}{1-\bar z^{-1}T},
          \qquad b=|C_D(1/w)|.
~~~

Then $b>0$ by coprimality, and

~~~math
        N\ll\frac1U\left(\ln\frac{2}{hU}+\frac hU+
                       \ln^+\frac1b\right).              \tag{2}
~~~

In particular $b=1$ when the denominator is cyclotomic and the expanding root belongs to the numerator.

## The recurrence with both signs

Write $`C_A,C_B`$ for the two products defined as in (2). Each has constant coefficient one and boundary modulus equal to the corresponding Mahler measure. In particular

~~~math
 \|C_A\|_\infty,\ \|C_B\|_\infty\le e^h,\qquad
 \|C_A-1\|_2,\ \|C_B-1\|_2,\ \|C_A C_B-1\|_2\ll\sqrt h
~~~

by Parseval for small $h$. In formal power series define

~~~math
 \Delta=-\log(C_A/C_B),\qquad g=C_A C_B-1,\qquad
 J(0)=0,\qquad J'=C_A C_B'-C_B C_A'.
~~~

Here $`\Delta_n`$ is $`R_n`$ for the second choice of $v$. We have $\Delta'+g\Delta'=J'$ and $`\|J\|_2\ll\sqrt h`$. For the latter use the identity for analytic series $F$ vanishing at zero,

~~~math
 \|F\|_2^2=2\int_{|z|\lt1}|F'(z)|^2\ln(1/|z|)\,\frac{dx\,dy}{\pi}.
~~~

This follows by integrating each monomial in polar coordinates. It bounds the norm of the primitive of $`C_A C_B'`$ by $`\|C_A\|_\infty\|C_B-1\|_2`$, and likewise with $A,B$ interchanged.

For the first choice of $v$ we have $`\Delta_n=R_n+\rho_n`$, where
$`\rho_n=\sum_i\sigma_i(1-e^{-nu_i})e^{2\pi\mathrm i n\theta_i}/n`$.
Since $`\sum_i u_i=2h`$, $`|\rho_n|\le2h`$. The [Fejér estimate for the differentiated product](integer-traces-and-displacement-of-the-angles.md#no-large-jump-in-the-error-sequence) applies unchanged with $g$ in place of the series there. It uses only its bounded supremum norm and sums the absolute bounds for the individual roots, so signs are allowed. Consequently for either sequence,

~~~math
 R_m=J_m-\sum_{j+k=m}\frac{k}{m}g_jR_k+\epsilon_m,\qquad
       |\epsilon_m|\ll h,\qquad \|J\|_2+\|g\|_2\ll\sqrt h .           \tag{3}
~~~

The sum uses positive indices. For the second sequence $`\epsilon_m=0`$. A bounded sequence of coefficients of $\Delta$ would give a holomorphic logarithm on the disk for $`C_A/C_B`$, which has an uncancelled zero or pole there. Hence $R$ is unbounded for both choices.

## Why this point of the lattice is closest

Use [the estimate over multiples (4)–(5)](applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index) on (3). Its proof allows the linear term $J$ and the convolution factor $g$ to be distinct, since the linear term uses just Cauchy–Schwarz, and the Hilbert matrix estimate uses only $`\|g\|_2`$. On every prefix,

~~~math
      \sup_{q\ge1}\sum_{a\le N/q}|R_{aq}|/a
                        \ll \sqrt h(1+\|R_{\le N}\|_2).
~~~

At the stopping index (3) gives $`|R_N|\ll\sqrt h+c`$, hence $`\|R_{\le N}\|_2\le2c/\sqrt h`$ for small $h$ depending on $c$. Choose $c$ small and then $`h_0`$ small enough to make the displayed supremum at most $1/4$. For **every** $`f\in\Lambda_N`$ the [integer Fourier inequality (2)](applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality) gives

~~~math
  \sum_{n\le N}|R_n f_n|
        \le\sum_{q\le N}|f_q|^2
                       \sum_{a\le N/q}|R_{aq}|/a
        \le \tfrac14\|f\|_2^2 .
~~~

Now $`t_n/n`$ belongs to the lattice by [integer Euler factorization](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences) applied to each polynomial. Take $`f=(t_n/n)_{n=1}^N-w`$. Expanding $`\|f-R_{\le N}\|_2^2`$ proves (1) with the stated margin.

The same proof works simultaneously for all nonnegative weights $`\omega_n`$ with $`\omega_{aq}\le\omega_q`$ for $aq\le N$. Indeed, the factor $`\omega_{aq}`$ inside the sum over multiples can be replaced by $`\omega_q`$. Thus

~~~math
 \sum_{n\le N}\omega_n|y_n-w_n|^2
        \ge\sum_{n\le N}\omega_n\left(
             |R_n|^2+\tfrac12|t_n/n-w_n|^2\right).
~~~

For instance the same traces minimize the distance at **every Abel weight** $`\omega_n=r^n`$, $0\lt r\le1$, and on every subset closed under taking divisors. With $r=e^{-1/N}$ the minimum squared distance is still $\gg1/h$ even if we extend the weighted sum on the left to infinity using any fixed quotient of cyclotomic products.

## A finite cutoff from a pole or zero

Interchange $A,B$ if necessary so $A(w)=0$. Put $a=1/w$ and denote the zeros of $`C_A,C_B`$ by $`s_i`$ with $`s_i=1/z_i`$ for $`|z_i|>1`$. Use the local quantity

~~~math
     D_a=\sum_{|z_i|>1}\frac{U u_i}{U^2+|s_i-a|^2}
                    \le h/U .
~~~

We will prove (2) with $`D_a`$ in place of $h/U$. First we find a circle centered at $a$, of radius at most $U/100$, enclosing different numbers of zeros of the two products, on which

~~~math
        |C_A C_B|\ge \exp(-C(D_a+\ln^+(1/b))).                     \tag{5}
~~~

To see this put $r(t)=Ue^{-t}/100$ for $t\ge0$. Write $`m_A(t),m_B(t)`$ for the counts strictly inside the circle of radius $r(t)$. On a point $T$ of that circle the attenuation of an individual factor, after normalization to boundary modulus one, is

~~~math
 \ln\left|\frac{1-\bar s_i T}{T-s_i}\right|
       =\frac12\ln\left(1+
           \frac{(1-|T|^2)(1-|s_i|^2)}{|T-s_i|^2}\right).
~~~

If $`|s_i-a|\ge U/4`$, this is at most a constant times the corresponding term of $`D_a`$. The remaining zeros have $`u_i\gg U`$, so there are $`O(D_a)`$ of them and $`m_A(t)+m_B(t)\ll D_a`$.

Also,

~~~math
      \int_0^\infty m_B(t)\,dt
        =\sum_{s_i\text{ from }B}\ln^+\frac{U}{100|s_i-a|}
        \le \ln M(B)-\ln b ,
~~~

by the attenuation formula at $a$, since $`|1-\bar s_i a|\ge1-|a|\ge U/2`$. Choose $`T_0`$ so $`E=\{0\le t\le T_0:m_A(t)>m_B(t)\}`$ has length one. This is possible because $a$ belongs only to the first zero list. Off $E$ in this interval $`m_A\le m_B`$, so

~~~math
     \int_0^{T_0}(m_A+m_B)\,dt\ll D_a+\ln^+(1/b).
~~~

Here $`D_a\ge1`$ from the root at $a$ and $h$ is small.

For $`|s_i-a|\lt U/4`$ set $`t_i=\ln(U/(100|s_i-a|))`$, allowing $+\infty$. Except for circles through a zero,

~~~math
  |T-s_i|\ge\max(r(t),|s_i-a|)(1-e^{-|t-t_i|}).
~~~

Since $`|1-\bar s_i T|\ll U`$, the attenuation is bounded by

~~~math
     C+\min(t,(t_i)_+)-\ln(1-e^{-|t-t_i|}).
~~~

Use the limiting expression for $`t_i=+\infty`$. The middle terms sum to $`\int_0^t(m_A+m_B)`$ and the last term for each root has bounded integral over the whole line, by integrability of the logarithm at zero and exponential decay. Averaging the sum of these uniform bounds over $E$ proves (5) for some circle containing no zero on its boundary.

Now let $`V(T)=\sum_{1\le n\lt N}\Delta_n T^n`$. The analytic function

~~~math
                    W=J'-V' C_A C_B
~~~

vanishes to order at least $N-1$ at zero since formally $`J'=\Delta' C_A C_B`$. On $`|T|=e^{-U/2}`$,

~~~math
            |W(T)|\ll U^{-1}\left(1+(hU)^{-1/2}+h/U\right).
~~~

Indeed $J'=O(1/U)$ by Cauchy's estimate. For the derivative of the prefix of $R$ use Cauchy–Schwarz with $`\|R_{\lt N}\|_2\lt c/\sqrt h`$ and $\sum n^2 e^{-(n-1)U}\ll U^{-3}$. The correction from $`\rho_n`$ is $O(h/U^2)$.

On our circle $`|T|\le e^{-U}+U/100`$, so the bound for $W$ gains a factor $\exp(-c'(N-1)U)$ by the maximum principle applied after division by $T^{N-1}$. But the integral

~~~math
                \frac1{2\pi\mathrm i}\oint\frac{W}{C_A C_B}\,dT
~~~

equals the number of zeros of $`C_B`$ inside minus that of $`C_A`$, by logarithmic differentiation. Its absolute value is at least one. Using (5) and the radius bound, then taking logarithms, gives

~~~math
            NU\ll \ln(2/(hU))+D_a+\ln^+(1/b)
~~~

as claimed. In particular if the other side is cyclotomic and $U\ge\eta h$ for some fixed $\eta>0$, then $`N\ll_\eta h^{-1}\ln(1/h)`$.

## A separation result on the circle

Let $Q$ be any quotient of cyclotomic products and $G=A/(B Q)$. Let $`F_G(x)`$ count the arguments of zeros minus those of poles up to $x$, with the linear term of the same total mass subtracted. Put $`\mathcal L_G(x)=\ln|G(e^{2\pi\mathrm i x})|`$. Use normalized circle measure and write $`\mathop{\mathrm{sd}}`$ for the centered $L^2$ norm. For $`0\lt h\le h_0`$, by (1) and the [Fourier identities](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences) applied with signs,

~~~math
     \boxed{\displaystyle
      \min\{\mathop{\mathrm{sd}}(F_G),\mathop{\mathrm{sd}}(\mathcal L_G)\}
                            \gg h^{-1/2}.}                          \tag{4}
~~~

Indeed $`\|y-w\|_2`$ on the entire positive axis is $\sqrt2\pi$ or $\sqrt2$ times the respective norm, where $w$ records the normalized traces of $Q$. This also compares **two different** irreducible units up to independent cyclotomic corrections, using the sum of their logarithmic measures.

For example, suppose $P$ is a monic irreducible polynomial of a nontorsion unit with $\ln M(P)=H$ and $a\ne b$ are positive integers. Use $P(X^a)/P(X^b)$ after cancelling common factors. Its reduced height $h$ is at most $2H$ since substitution preserves Mahler measure. It is positive since the maximum root moduli differ. If $`\mathcal L(x)=\ln|P(e^{2\pi\mathrm i x})|`$, this gives

~~~math
       \inf_Q\|\mathcal L(ax)-\mathcal L(bx)
                  -\ln|Q(e^{2\pi\mathrm i x})|\|_2\gg H^{-1/2}
~~~

for small $H$, uniformly in the two integers. The expression has mean zero. No bound on the number of cyclotomic factors is needed. To get a uniform gap from (4) one would still need a bounded distance for some such comparison along every hypothetical sequence with $H\to0$.
