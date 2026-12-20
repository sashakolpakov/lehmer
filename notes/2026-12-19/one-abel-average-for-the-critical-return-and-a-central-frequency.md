# One Abel average for the critical return and a central frequency

We compare a single value of a generating function to the critical signed count at the original bit length. The error is expressed in terms of two ordinary subset counts. On the small critical branch this gives a logarithmic lower bound on the cosine loss around **every** position with a large angle, simultaneously for all frequencies in the original prime cycle.

## The prime calculation

Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. The prime $p$ has $n=2^j$ bits and $x$ has order at least $n$. Use

~~~math
 \begin{gathered}
 Y_w=\#\left\{\sum_{i=0}^{w-1} b_i x^i:b_i\in\{0,1\}\right\},\qquad
 h=\ln(Y_n)/n,\qquad Q=2\ln Y_n-\ln Y_{2n},
 \\ Z_w(z)=\sum_{\substack{v\in\{0,\pm1\}^w\\\sum_{i\lt w}v_i x^i=0}}
                       z^{|\mathrm{supp}\,v|}.
 \end{gathered}
~~~

Thus $h\to0$, $Q\ll nh/j$ and $Q\ge0$. Define the Abel average

~~~math
        \mathcal A(r)=\frac{(1-r)^2}{h}
                    \sum_{w\ge1}r^{w-1}\ln Z_w(h/2),\qquad 0\lt r<1.
~~~

The weights on $\ln Z_w(h/2)/(wh)$ are nonnegative and sum to one. We use just $r=e^{-1/n}$ and write $\mathcal A=\mathcal A(e^{-1/n})$.

**Theorem.** On these inputs

~~~math
 \boxed{\displaystyle
   \left|\mathcal A-\frac{\ln Z_n(h/2)}{nh}\right|
           \ll\frac Q{nh}+(1+1/h)e^{-1/(4h)}.}                        \tag{1}
~~~

In particular the critical value is $o(nh)$ in logarithms if and only if $\mathcal A=o(1)$. One can truncate the Abel series at $\lfloor n/(4h)\rfloor$ within the second error in (1). There is no limit at fixed prime implicit in the assertion.

For a window radius $1\le w\le n$ put

~~~math
       E_w=\mathcal A+h+\frac Q{wh},\qquad
       \Delta_w(\xi)=\sum_{i=1-w}^{w-1}
                 (1-\cos(2\pi\xi x^i/p)).
~~~

Take a fixed $0<c\le2$. Uniformly whenever $E_w\to0$ and $|1-\exp(2\pi i\xi/p)|\ge c$,

~~~math
 \boxed{\displaystyle
     h\Delta_w(\xi)\ge
        \ln(1/E_w)-\ln\ln(1/E_w)-O_c(1).}                            \tag{2}
~~~

The window can be moved to any exponent by replacing $\xi$ by $\xi x^a$. For instance, when $\mathcal A=o(1)$ every radius with $Q/h=o(w)$ through $n$ works. The lower bound diverges even though the central angle condition concerns only one term.

## The Abel comparison

We specify the inputs used from [the cut estimate, Theorem 2](the-pressure-loss-at-every-cut-of-a-sparse-return.md#a-bound-by-the-dependence-in-a-short-block) and the [bounds for a word before reduction, (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). There is a lifting unit $\alpha$ of log measure $H\sim h$ with $nh-nH=Q+O(Q/\ln(1/h))$. Its degree $D$ satisfies $D\ln n=o(n)$, and $\ln(1/h)=o(\ln n)$. Let $Z_w^\alpha$ denote the native signed count, and put

~~~math
       P(z)=\lim_{w\to\infty}w^{-1}\ln Z_w^\alpha(z),\qquad
       D_w(z)=wP(z)-\ln Z_w^\alpha(z).
~~~

For $0<z\le h$ and $1\le w\le n$,

~~~math
                         0\le D_w(z)\ll Q .                            \tag{3}
~~~

Indeed the cited theorem bounds it by $b a+O(D)$ on taking its parameter $L=0$, with $b=O(Q/H)$ and $a=\ln(1+2z)-P(z)\le2h$. Here $D\ll Q$. The estimate uses its general bound (3) for $0<z\le1/2$. Nonnegativity and subadditivity follow by concatenation, so $D_w(z)\ll Q(1+w/n)$ at every width.

Through $m=\lfloor n/(4h)\rfloor$ the native and modular signed returns coincide. A nonzero native reading at width at most $m$ has log absolute norm at most $mH+D\ln m\le (1/4+o(1))n<\ln p$. Vanishing upon reduction would force the norm to be divisible by $p$.

In the Abel average of the native counts, replacing $\ln Z_w^\alpha(h/2)$ by $wP(h/2)$ thus costs at most

~~~math
        C\frac Qh(1-r)^2\sum_{w\ge1}r^{w-1}(1+w/n)
                 =C\frac Qh(1-r+1/n)\ll Q/(nh).
~~~

At every width both normalized logarithms lie in $[0,1]$. The cost of replacing the native average by the modular one is therefore at most

~~~math
       (1-r)^2\sum_{w>m}w r^{w-1}
            =r^m(1+m(1-r))\ll (1+1/h)e^{-1/(4h)} .
~~~

Thus the average differs from $P(h/2)/h$ by at most the right side of (1), as does the value at $n$ by (3). This proves both directions. The input controlling the converse is the bound on the cost of cutting a return.

## Translating one character

Write $F_w(t)$ for the average of $\exp(t\sum_{j<w}\Re\chi(x^j))$ over all additive characters of $\mathbb F_p$. Then

~~~math
     \frac{\ln F_w(h)}{wh}
          \le\frac{P(h/2)}h+O(h)\ll E_w .
~~~

Indeed $e^{h\cos y}\le(1+h\cos y)e^{O(h^2)}$, and integration of the product of the linear factors gives $Z_w(h/2)$. For $t=(1+\delta)h$, $0<\delta\le1$, the reverse comparison $e^{t\cos y}\ge1+t\cos y\ge0$, (3) and the [collision lower bound](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) give

~~~math
 \frac{\ln F_w(t)}{wh}\ge\frac{P(t/2)}h-O(Q/(wh))
     \ge\frac{\ln(1+t)-H}{h}-O(Q/(wh))\ge\delta-O(E_w).
~~~

Convexity gives $1-(\ln F_w)'(t)/w\ll E_w/\delta$. Under the character law with density $\exp(t\sum_{j<w}\Re\chi(x^j))/F_w(t)$ there is consequently an index $0\le j<w$ with

~~~math
                 \mathbb E_t|\chi(x^j)-1|^2\le C E_w/\delta .
~~~

This same index works before choosing $\xi$. Translate the random character by the character of frequency $\xi x^{-j}$. By the central angle condition, the event $|\chi(x^j)-1|\ge c/2$ has probability at most $b=C_c E_w/\delta$ before translation and at least $1-b$ afterwards. As in the [entropy bound for phase translates](the-nuclear-norm-of-phase-translates-at-critical-pressure.md#the-logarithmic-cost-of-translating-a-phase-orbit), the relative entropy of the translated law against the original is at most $t\Delta_w(\xi)$, since the exponents range from $-j$ to $w-1-j$. Restriction to the event gives the lower bound $(1-b)\ln(1/b)-\ln 2$. Set $\delta=1/\ln(1/E_w)$ to obtain (2).

In particular, a frequency with a fixed central angle separation and $h\Delta_w(\xi)=O(1)$ at a radius $w$ with $Q/(wh)\to0$ would force a positive lower bound for the Abel average. The proof leaves open whether such frequencies exist and whether the mean itself must vanish in general.
