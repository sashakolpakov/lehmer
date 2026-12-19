# One doubling step and the fourth moment of an ordinary mask

There is a direct quantitative test for a random mask using ordinary bits on the **same** positions throughout. Taking four independent copies reaches the full exponent. The gain from the first copy to the second controls all the remaining loss, within an absolute factor. We give both sides and a frequency test for a failure.

## The finite quantities

Let $g_1,\ldots,g_N$ be any elements of $\mathbb F_p$ for primes $p>4$, $a>0$, $M=aN\ge24$, $L=\ln2$, and $s=\lfloor M/L\rfloor\le N$. Put

~~~math
  C(\xi)=N^{-1}\sum_{i=1}^N\cos(2\pi\xi g_i/p),\qquad
    E=\ln\mathbb E_\xi e^{M C(\xi)},\qquad
    U=\max_{|I|=s}\left(\ln\left|\left\{\sum_{i\in I}c_i g_i:
                c_i\in\{0,1,2,3,4\}\right\}\right|-M\right)_+ ,
~~~

where $\xi$ is uniform. For powers $g_i=x^{i-1}$, the [critical moment and large coefficient conditions](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md) give $E+U=o(M)$ as $a\to0$ and $M\to\infty$. We only use the upper moment for the lower bounds on entropy.

Take $I$ uniform of size $s$. With $I$ fixed let $X$ be the sum of independent fair binary digits times $g_i$ for $i\in I$. Let $S_k$ sum $k$ independent copies of $X$ with that same $I$. Put

~~~math
   W_I(\xi)=\prod_{i\in I}\cos^2(\pi\xi g_i/p),\qquad
   q_k(I)=\Pr(S_k=S'_k)=\mathbb E_\xi W_I(\xi)^k,
~~~

with an independent copy on the right of the equality event. The integral is Fourier inversion. For $j=0,1,2$ let $\mathsf H_j$ denote respectively log support size, Shannon entropy and negative log collision probability. Set

~~~math
      D_j=M-\mathsf H_j(X),\qquad
      d_j=\mathsf H_j(S_2)-\mathsf H_j(X).
~~~

All $D_j,d_j$ are nonnegative. The first assertion uses $sL\le M$, and independent addition cannot decrease any of the three entropies.

## Quantitative comparison

For $u>0$, with probability at least $1-e^{-u}$ in the mask,

~~~math
 \begin{aligned}
    & M-E-u\ \le\ -\ln q_4(I)\le\mathsf H_1(S_4)
                      \le\mathsf H_0(S_4)\ \le\ M+U ,
    \\ &\boxed{\quad
           d_j-U\ \le\ D_j\ \le\ c_j d_j+E+u
                     \quad (c_0=4,\ c_1=c_2=3).\quad}
 \end{aligned}                                                       \tag{1}
~~~

The same inequalities hold in expectation with $u=0$. In particular under $E+U=o(M)$, the ordinary collision threshold is equivalent to

~~~math
           \ln\frac{q_1(I)}{q_2(I)}=o(M)                              \tag{2}
~~~

in probability or in mean. The two probabilities are counts of matching pairs of ordinary words and matching pairs of two-word sums respectively, divided by $4^s$ and $16^s$. The support test is $\ln(|A+A|/|A|)=o(M)$ for $A=\mathrm{supp}(X)$. The same conclusion for Shannon entropy uses $d_1$. For each entropy the single size implies the lower profile $\min(t L,M)-o(M)$ at all sizes $t$ along a random permutation. Use the one-bit bound downwards and monotonicity upwards.

### Why four copies suffice

For any fixed $\xi$ average over the positions first. For nonnegative $v_1,\ldots,v_N$,

~~~math
             \mathbb E_I\prod_{i\in I} v_i
                         \le\left(N^{-1}\sum_i v_i\right)^s .
~~~

Indeed replacing the largest and smallest entries by their mean increases the elementary symmetric average weakly since the only nonlinear term involves their product with a nonnegative coefficient. Iteration converges to the constant list by the decrease in sum of squares.

Take $v_i=\cos^8(\pi\xi g_i/p)$. Its mean over positions is

~~~math
   1-\beta+\beta V(\xi),\qquad
   \beta=\frac{93}{128},\qquad
   V(\xi)=\frac{56C(\xi)+28C(2\xi)+8C(3\xi)+C(4\xi)}{93}.
~~~

The constant coefficient is $35/128$. By convexity and invariance of uniform frequencies under each of the four multipliers, $\mathbb E_\xi e^{M V(\xi)}\le e^E$. If $s\beta\ge M$, then since $V\le1$,

~~~math
     \mathbb E_I q_4(I)\le\mathbb E_\xi e^{-s\beta(1-V(\xi))}
                                             \le e^{-M+E}.            \tag{3}
~~~

Here $s\beta\ge M$ follows from $M\ge24$ and $\beta=93/128>L$.

Use Markov for the probability result and Jensen for the expectation. The argument actually needs only $s\ge\lceil128M/93\rceil$ in (3).

There is slack in the exponent four. Extend $q_k$ to real $k>0$ by the integral and define

~~~math
            \theta=\frac{128}{5}\left(\frac Ms-\frac{11}{16}\right),
                       \qquad \kappa=3+\theta .
~~~

We have $0<\theta<1$ and $\kappa\to 3+(128\ln2-88)/5<3.145$. In (3) we can replace $q_4$ by $q_\kappa$. Indeed for $z=\cos^2(\pi\xi g_i/p)$ use

~~~math
                 z^{3+\theta}\le (1-\theta)z^3+\theta z^4 .
~~~

The cosine expansion of $z^3$ has constant $5/16$ and nonnegative remaining coefficients by the binomial formula. Thus the new nonconstant coefficients are nonnegative and sum to $(1-\theta)11/16+\theta(93/128)=M/s$. This gives the same exponential bound exactly at the required slope. Hence we may take the event in (1) to be $q_\kappa\le e^{-M+E+u}$.

### Returning to one copy

Since $S_4$ has at most $e^{M+U}$ outputs and the entropies are nondecreasing, $d_j\le D_j+U$. In the other direction the gains from successive copies are nonincreasing for $j=1,2$. For Shannon entropy the gain is the information about the last summand in the sum, which cannot increase when an independent summand is added. For collision entropy $\ln q_k$ is convex in $k$ by Cauchy–Schwarz. Thus

~~~math
           \mathsf H_j(S_4)\le\mathsf H_j(X)+3d_j\quad(j=1,2).
~~~

In fact one may take $c_2=\kappa-1$ in (1), since Hölder gives convexity of $\ln q_k$ at all positive real indices and hence $-\ln q_\kappa\le\mathsf H_2(X)+(\kappa-1)d_2$.

For log support use $|4A|\le |A|(|A+A|/|A|)^4$ by the [minimal expansion subset argument](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md#log-support). Together with (3) these prove (1). In particular no passage to an unbounded number of summands is needed. The [amplitude argument](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md#the-optimal-size-with-public-amplitudes) gives a different conclusion in which there are still just two choices on every position.

## A frequency interval forced by a deficit

At fixed $I$ give frequencies the law $\nu_I$ with density $W_I/q_1(I)$ against the uniform law, and put $T=-\ln W_I$. Then $q_k/q_1$ is the Laplace transform of $T$ at $k-1$. In particular (2) measures the mass near the left endpoint on the exponential scale. For any fixed $\eta>0$,

~~~math
 e^{-\eta M}\nu_I(T\le\eta M)\le q_2/q_1
                            \le \nu_I(T\le\eta M)+e^{-\eta M}.
~~~

Thus along a deterministic sequence with $M\to\infty$, (2) is equivalent to $\nu_I(T\le\eta M)\ge e^{-o(M)}$ for every fixed $\eta>0$. For the converse take a lower limit at fixed $\eta$, then let $\eta$ decrease to zero.

There is a stronger localization on the event $q_\kappa\le e^{-M+E+u}$. For every $v>0$,

~~~math
 \boxed{\displaystyle
    \nu_I\left(\frac{D_2-E-u-v}{\kappa-1}\le T\le M-D_2+v\right)
                                  \ge1-2e^{-v}.}                      \tag{4}
~~~

Indeed $\mathbb E_{\nu_I}e^{-(\kappa-1)T}=q_\kappa/q_1\le e^{-D_2+E+u}$, while $\mathbb E_{\nu_I}e^T\le1/q_1=e^{M-D_2}$. Apply Markov at the two ends. A fixed deficit forces the ordinary collision integral to come almost entirely from exponentially small values of $W_I$ bounded between two specified exponential scales. The fourth moment gives exponentially little weight there. Indeed, on $T\ge\eta M$ the integral of $W_I^4$ is at most $e^{-(4-\kappa)\eta M}q_\kappa$. Divide by $q_4\ge e^{-M-U}$ and take $E+U+u=o(M)$ with any fixed $\eta>0$.

This finite comparison leaves (2) open. Even the full mask threshold at $M=aN=o(N)$ would still require a further argument to give a uniform exponential bound in the original width $N$.
