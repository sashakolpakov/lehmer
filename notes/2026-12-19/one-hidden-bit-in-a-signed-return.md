# One hidden bit in a signed return

A positive critical pressure forces some information about the first bit of an independent binary word to survive addition of a random return state. This holds for **every nonzero scaling of the binary word**, with both words at the original width. The scale may be chosen after the law of the return is known.

## The two experiments

Let $p$ be prime, $x\in\mathbb F_p^\times$, and $n$ a positive integer. Use independent fair bits $B_j$ and write

~~~math
        V_l=\sum_{j=0}^{l-1}B_jx^j,\qquad
        M=\ln|\mathop{\mathrm{supp}} V_n|,\qquad h=M/n .
~~~

Entropy $\mathsf H$, mutual information $\mathsf I$ and relative entropy $D$ are in nats. Independently of the bits, sample a length-$`n`$ word of digits $\xi_i$ giving a return,

~~~math
              S_0=0,\qquad S_i=xS_{i-1}+\xi_i,\qquad S_n=0 .
~~~

For its law $\nu$ and any $z\ne0$ in $\mathbb F_p$ put

~~~math
       J_\nu(z)=\frac1n\sum_{i=1}^n
                      \mathsf I(B_0\,;\,S_i+zV_n).
~~~

In other words, reveal the position of a uniform cut and the sum at that cut. The observer knows $z$. The return word and the other bits are hidden.

First, sample independent digits with probabilities $1/(1+h)$ at zero and $h/(2(1+h))$ at each of $1,-1$, then condition on the return. Write $\nu_h$ for this law and

~~~math
       Z_n(h/2)=
         \sum_{\substack{\xi\in\{0,\pm1\}^n\\S_n=0}}
                       (h/2)^{\#\{i:\xi_i\ne0\}} .
~~~

Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth, with $n$ the bit length of $p$. In particular $h\to0$ and $M\to\infty$. Then uniformly in $z\ne0$,

~~~math
        \boxed{\displaystyle
          \frac{\ln Z_n(h/2)}{M}-o(1)
                   \le \frac{J_{\nu_h}(z)}h\le1 .}                    \tag{1}
~~~

Second, let $a_k$ be the probability of a return from $k$ independent uniform choices of a power in the list $1,x,\ldots,x^{n-1}$ and a fair sign at each choice. Condition on this return, and let $\xi_i$ be the sum of the signs assigned to position $n-i$. Denote this law by $\nu^{(k)}$. For even $k\sim M$ we have

~~~math
        \boxed{\displaystyle
          1+\frac{\ln a_k}{M}-o(1)
                    \le \frac{J_{\nu^{(k)}}(z)}h\le1 .}               \tag{2}
~~~

Thus finding just one scale $z$ on each input with $J_\nu(z)=o(h)$ in either experiment implies the [critical pressure and adjacent return conclusions](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#the-test), including $a_{k+2}/a_k\to1$. The finite inequality below uses no assumption on orders or lifting.

## An entropy inequality in the prime cycle

Let $\nu$ be any return law on a finite digit alphabet, and $\pi$ a probability on that alphabet with $D=D(\nu\Vert\pi^{\otimes n})<\infty$. The alphabet may have several symbols giving the same digit. In this case write $C_i$ for the entire symbol and use its digit $\xi_i$ in the recurrence. Put $\overline H=n^{-1}\sum_i\mathsf H(S_i)$. For every $N>n$ and every $z\ne0$,

~~~math
 \boxed{\displaystyle
   \frac{\mathsf H(V_N)-\mathsf H(V_n)-\overline H}{N-n}
                  -\frac{D}{n}
       \le J_\nu(z)\le\frac{\mathsf H(V_n)}{n}\le h .}                \tag{3}
~~~

To prove it let $W$ have any independent law in $\mathbb F_p$. The exact identity

~~~math
 \begin{aligned}
 &\mathsf I(C_i\,;\, S_i+xW)-\mathsf I(C_i\,;\,S_{i-1}+W)
       \\ &\hspace{20mm}=
             \mathsf H(S_i+xW)-\mathsf H(S_{i-1}+W)
 \end{aligned}
~~~

holds because conditional on $C_i$ the two observations differ by an invertible affine map. Since the total returns, $S_i$ is determined by the future symbols $C_{i+1},\ldots,C_n$ by solving backwards. By data processing and the reverse chain rule,

~~~math
 \begin{aligned}
 \sum_i\mathsf I(C_i\,;\,S_i+xW)
      &\le \sum_i\mathsf I(C_i\,;\,C_{i+1},\ldots,C_n)
      \\ &=D-\sum_i D(\nu_{C_i}\Vert\pi)\le D .
 \end{aligned}
~~~

Drop the nonnegative second mutual information in the identity after moving it to the other side. The endpoint entropies at $S_0$ and $S_n$ cancel, giving

~~~math
          \sum_i \big(\mathsf H(S_i+xW)-\mathsf H(S_i+W)\big)
                                      \le D .                         \tag{4}
~~~

In fact one may replace $D$ by the sum of the mutual informations with the future in the preceding display.

For $l\ge n$ set $W=zV_l$. Conditional on $B_0$, the distribution of $S_i+zV_{l+1}$ is a translate of the law of $S_i+xW$. Hence the summand in (4) is

~~~math
     \mathsf H(S_i+zV_{l+1})-\mathsf H(S_i+zV_l)
                  -\mathsf I(B_0\,;\,S_i+zV_{l+1}).
~~~

The final mutual information is at most $`\mathsf I(B_0\,;\,S_i+zV_n)`$ by adding independent noise. Sum from $l=n$ through $N-1$. At the two ends use independence and $z\ne0$ to obtain

~~~math
     \mathsf H(S_i+zV_N)\ge\mathsf H(V_N),\qquad
     \mathsf H(S_i+zV_n)\le \mathsf H(S_i)+\mathsf H(V_n).
~~~

This gives the lower bound of (3). For the upper bound, discarding the independent noise $S_i$ can only increase the mutual information. The differences $`\mathsf H(V_l)-\mathsf H(V_{l-1})=\mathsf I(B_0\,;\,V_l)`$ decrease weakly by data processing, since $x$ is invertible and the bits are independent. Their average through $n$ bounds the last one from above.

Two boundary cases explain the terms in (3). A deterministic zero return has $J_\nu(z)=\mathsf H(V_n)-\mathsf H(V_{n-1})$ and the sum of mutual informations with the future is zero. The lower bound then follows from decreasing entropy increments. If $x=1$ and $p>2n$, even the deterministic zero return has $J_\nu(z)=O(1/n)=o(h)$, since $h=\ln(n+1)/n$. Indeed $V_n$ counts the ones and the posterior probability of the first bit being one is $V_n/n$. Its divergence from a fair bit is at most $4(V_n/n-1/2)^2$ by $\ln t\le t-1$, which has expectation $1/n$. Thus the entropy increment in (3) needs checking before drawing a conclusion on the scale of $h$.


## Entropy at twice the width and entropy of a state

For the selected near-minima we will use $N=2n$. The [bounds on the lift, (1)](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product) give a nontorsion algebraic unit $\alpha$ mapping to $x$ by reduction from $\mathbb Z[\alpha]$ to $\mathbb F_p$. Its degree $d$ and log Mahler measure $H$ satisfy

~~~math
                       H\sim h,\qquad d\ln n=o(M).
~~~

For every integer polynomial $F$ of degree less than $2n$ and coefficient one-norm at most $2n$,

~~~math
              |\mathop{\mathrm{Norm}}(F(\alpha))|
                   \le (2n)^d e^{2nH}\lt p
~~~

eventually, by multiplying the embedding bounds and using $M=o(n)$. A nonzero value reducing to zero would have norm divisible by $p$, since its principal ideal lies in the kernel of index $p$. Thus binary sums through $2n$ have exactly the native equality partition. The [native peak bound (5)](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) with $s=b=1$ gives

~~~math
             \mathsf H(V_{2n})\ge-\ln\max_y\Pr(V_{2n}=y)
              \ge 2nH(1-O(e^{-c/H}))\ge(2-o(1))M
~~~

for an absolute $c>0$. We also have $\mathsf H(V_n)\le M$.

Both experiments have $\sum_i|\xi_i|\le n$ eventually since $k\sim M=o(n)$. Their returns lift by the same norm test. For every possible state, its native representative satisfies

~~~math
                s_i=\sum_{j=1}^i \alpha^{i-j}\xi_j
                       =-\sum_{j=i+1}^n \alpha^{i-j}\xi_j .
~~~

For each embedding at a conjugate of modulus at most one use the first sum, and otherwise use the second. Thus the representative has modulus at most $n$ everywhere. There are at most $(6n)^d$ such algebraic integers in this field. Indeed subdivide each real coordinate and each real and imaginary coordinate of a complex pair into intervals of length $1/2$. Two distinct values in one box would have nonzero integral norm of their difference strictly below one in absolute value. Consequently $\overline H\le d\ln(6n)=o(M)$ for both laws. Equation (3) now yields

~~~math
                    J_\nu(z)/h\ge1-D/M-o(1).                         \tag{5}
~~~

## The two costs

For $\nu_h$ the reference $\pi$ is the independent digit distribution before conditioning. The return probability is $Z_n(h/2)/(1+h)^n$. Thus

~~~math
               D=n\ln(1+h)-\ln Z_n(h/2)
                      \le M-\ln Z_n(h/2).
~~~

This proves (1).

For the second experiment use independent site symbols, each the pair of positive and negative mark counts, independently Poisson with mean $k/(2n)$ apiece. The digit is their difference. The total number of marks has law $`\mathop{\mathrm{Pois}}(k)`$. Given exactly $k$ marks, the counts have the multinomial law of the signed walk, by the Poisson mass formula. Condition further on the return. For even $k$ the event has positive probability, since successive steps can be paired with their opposites. Its total relative entropy cost is

~~~math
              D=-\ln a_k-\ln\Pr(\mathop{\mathrm{Pois}}(k)=k)
                        =-\ln a_k+O(\ln(k+1))
~~~

by Stirling's formula. The identity and chain rule in (4) apply to these countable reference alphabets since the conditioned symbols have finite support. Equivalently one may combine all symbols with more than $k$ marks into a single unused symbol. This proves (2).

For a quantitative consequence, take any subsequence with the pressure limit $P$ and put $s=\lim\sqrt{a_{k+2}/a_k}$ as in the [even moment and ratio formulas (5) and (7)](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#from-a-moment-to-a-ratio). There $0<s\le1$, the minimizing parameter is $1/s$, and

~~~math
       \liminf \min_{z\ne0}\frac{J_{\nu^{(k)}}(z)}h
              \ge P(1/s)+\ln s
              \ge 1/s-1+\ln s
              \ge \tfrac12(1-s)^2 .
~~~

Here $`P(\lambda)\ge(\lambda-1)_+`$, and $1/s-1+\ln s$ is the integral of $(1-u)/u^2$ from $s$ to $1$. For the first experiment the lower bound in (1) similarly tends to $P(1)$ by the [comparison of signed and exponential weights](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#what-is-needed-from-the-generating-function). It remains open whether some scaling in either experiment always reduces the information to $o(h)$. We have only proved sufficiency for the critical pressure test.
