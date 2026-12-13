# The clock scale at which power walks lose linear distance

Fix an algebraic unit $\alpha$ with a conjugate of modulus $R>1$. Let $v_\alpha(t)$ be the limiting expected word distance divided by $n$ after $\lfloor tn\rfloor$ independent uniform **nonholding** signed steps on the first $n$ powers. The generators in the word metric are the same powers, with repetitions allowed. The usual half-lazy walk at $n$ steps has limiting speed $v_\alpha(1/2)$. Coupling the number of nonholding steps costs $O(\sqrt n)$ in expected distance. At each fixed $\alpha$ with $M(\alpha)<2$ and fixed finite $t$, the same limit holds at every sufficiently large reducing prime with $n=\lfloor\log_2p\rfloor$: words of cost at most $2\lceil tn\rceil$ have nonzero norms bounded by $(2\lceil tn\rceil)^{\deg\alpha}M(\alpha)^n<p$ whenever their native reading is nonzero. [Existence of the speed curve](when-a-random-short-power-walk-first-admits-an-algebraic-shortcut.md)

For a real Salem number $\beta$ write $H=\ln\beta$ and $g_0=\ln(1/H)/H$. Along any family with $H\to0$, the following two regimes hold, taking the width limit first at each source and clock,

```math
 \begin{split}
          t g_0\to0 &\quad\Longrightarrow\quad v_\beta(t)/t\to1,
          \\ t g_0\to\infty &\quad\Longrightarrow\quad v_\beta(t)/t\to0.
 \end{split}
```

In the transition range $t g_0\to x\in(0,\infty)$ we have

```math
        \frac{x}{1+x}\ \le\ \liminf g_0v_\beta(t)
               \ \le\ \limsup g_0v_\beta(t)\ \le\ \min\{x,2\}.
```

These estimates locate the change of scale independently of the degree. They do not determine the limiting curve at a fixed intermediate $x$. The following lower estimate uses any single expanding conjugate, including a nonreal one.

## Keeping random indices apart

Set $h=\ln R$ and $g=\lceil\ln(8/(1-R^{-1}))/h\rceil$. For every integer $\ell\ge2$,

```math
     F(v_\alpha(t))\ \ge
     \ \frac{\ln\ell}
          {\ell[(1-e^{-t\ell})^{-1}+\lceil g/\ell\rceil]},
     \qquad
     F(u)=\mathop{\rm arsinh}(u)+u\mathop{\rm arsinh}(1/u).
```

Here $F(0)=0$ by continuity. At Poisson time of mean $tn$, different sites receive independent Poisson counts of mean $t$. Divide the list into consecutive cells of length $\ell$, dropping the incomplete last cell from the selection. The complete cells are independently occupied with probability $q=1-e^{-t\ell}$. Retain the first occupied cell, skip the next $\lceil g/\ell\rceil$ cells, then repeat. By the law of large numbers for these independent geometric waiting times, the retained count divided by $n$ tends in probability to $`\rho=1/\{\ell[q^{-1}+\lceil g/\ell\rceil]\}`$.

Generate the events within each occupied cell by independent uniform choices of site given its count. Reveal the counts, all signs, and all positions except for one designated event in each retained cell. If $s$ cells are retained the remaining readings are uniform on $\ell^s$ distinct native values. Indeed, use the expanding conjugate at the highest cell where two choices differ. Its contribution has modulus at least $(1-R^{-1})R^j$ for the larger exponent $j$. Every earlier retained cell contributes a difference of two powers. The sum of their moduli is at most $2R^jR^{-g}/(1-R^{-g})<(1-R^{-1})R^j$, by the guard between cells. This proof allows arbitrary signs, repeated events, and arbitrary positions in the exposed part.

A ball of radius $\lfloor un\rfloor$ in any such word metric has at most $\exp(nF(u))$ elements. Bound the count by $z^{-un}[(1+z)/(1-z)]^n$ and minimize in $0<z<1$. When $F(u)<\rho\ln\ell$, the conditional probability of hitting the ball is exponentially small on the event $s/n\ge\rho-\epsilon$, for sufficiently small $\epsilon>0$. Hence its unconditional probability tends to zero. Coupling Poisson time back to fixed time changes expected distance by $O(\sqrt{tn})$, proving the estimate.

Since $q^{-1}\le1+1/(t\ell)$, the denominator is at most $g+1/t+2\ell$. If $W=g+1/t\to\infty$, take $\ell=\lfloor W/(\ln W)^2\rfloor$. Then $F(v_\alpha(t))\ge(1-o(1))\ln W/W$. Using $F(u)=u\ln(2e/u)+O(u^3)$ at zero yields $v_\alpha(t)\ge(1-o(1))/W$, with an error depending only on $W$. This gives all the stated lower bounds since $g/g_0\to1$ at a real Salem number. Also $v_\alpha(t)\le t$ by the path itself.

## A clock-independent upper bound at the real Salem source

For $1<\beta<2$ put $s=\lfloor1+\ln(1/(\beta-1))/\ln\beta\rfloor$. For every fixed finite $t>0$ one has $v_\beta(t)\le2/s$. Here is a direct proof which needs no point-mass estimate at the chosen time.

Use the ordinary fixed-time walk. Its contracting coordinate has bounded expected absolute value, and its neutral-coordinate vector has expected norm $O_{\beta,t}(\sqrt n)$ by centering and the second moment. Its expanding real coordinate divided by $\beta^{n-1}$ has bounded expected absolute value by geometric summation. Subtract an integer multiple of the top power, of bounded expected cost, leaving an expanding reading of magnitude less than $\beta^{n-1}$. From its magnitude greedily subtract the largest power it contains, stopping below one, and restore the sign. After choosing index $j$ the remainder is strictly below $(\beta-1)\beta^j\le\beta^{j-s+1}$. Thus the correction uses at most $n/s+1$ terms.

Cancel the neutral reading of **each** greedy term to within $\epsilon$ in every neutral coordinate by one oppositely signed power from a fixed finite list of indices $I$. Such a list exists since the forward orbit on the neutral torus has compact closure, unchanged by deleting any finite prefix. Choose its starting index sufficiently late that all the chosen powers have contracting modulus at most $\epsilon$. The cost so far is at most $2n/s+O_{\beta,t}(1)$ in expectation. The new expanding error is $O_{\beta,\epsilon,t}(n)$; another real greedy correction needs only $O_{\beta,\epsilon,t}(\ln(2n))$ steps. Its contributions to the other coordinates are of that order at most. The remaining neutral and contracting errors have total expected magnitude at most $O_\beta(\epsilon n/s)+o_{\beta,\epsilon,t}(n)$, and the expanding error is bounded. Use the first $\deg\beta$ powers as an integral basis to remove that residual at cost bounded by a fixed source-dependent constant times the sum of the embedding norms. First take $n\to\infty$, then $\epsilon\downarrow0$. This proves $v_\beta(t)\le2/s$. [Greedy spacing at a Salem source](../../solved-conjectures/research/lehmer-mahler-measure/how-sparse-can-a-binary-representative-of-a-salem-sum-be.md)

Finally $s/g_0\to1$. The upper bound therefore proves the asserted loss of distance relative to time when $t g_0\to\infty$, including clocks that still tend to zero in that range. At the particular half-lazy clock the sharper leading relation $v_\beta(1/2)\sim1/g_0$ uses the full endpoint estimate. [Sharp fixed-clock estimate](signed-greedy-expansions-and-the-speed-at-lehmers-number.md)
