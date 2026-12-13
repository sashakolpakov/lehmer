# Counting the ends of long squaring runs by their relative norms

Consider a squaring run with $\ell$ vertices $x_0,x_0^2,\ldots,x_0^{2^{\ell-1}}$ at one prime. Put $m=2^{\ell-1}$ and $t=a/m$, where $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Require at every vertex multiplicative order at least $\lceil\log_2p\rceil$ and maximal dissociated size below $\delta a$ on its first $a$ powers. Fix $0<\delta<0.67$.

For every $T\ge3$ there is a single list of algebraic endpoints covering **all** these runs with $t\le T$ at all sufficiently large primes. The logarithm of its size is

```math
 O_\delta\!\left(\frac{T\ln\ln(3T)}{\ln(2T)}\right).
```

The same bound counts possible reduced endpoints at each prime. The list is subexponential in $T$ even though the available degree bound for an endpoint is $O_\delta(T\ln^3(2T))$. Counting directly at this degree and at the endpoint's fixed measure cap loses that conclusion.

## Encoding an endpoint by a smaller measure

Use the joint lift of the run. There is a nontorsion algebraic unit $\alpha$ at the first vertex, with $\beta=\alpha^m$ at the last. Put $F=\mathbb Q(\beta)$, $d=[F:\mathbb Q]$, $e=[\mathbb Q(\alpha):F]$, and $q=m/e$. Each squaring has degree drop one or two, so $q$ is a positive power of two or one. Write $H(z)=\ln M(z)$ for the log Mahler measure of the minimal polynomial of $z$. For $U_\delta=\tfrac12(\ln23)\delta/(0.67-\delta)$ the run gives

```math
 d<\delta q t,\qquad H(\beta)=qH(\alpha)\lt U_\delta.
```

The first inequality uses $de=\deg\alpha<\delta a$. Let $v=N_{\mathbb Q(\alpha)/F}(\alpha)$. Since $v^m=\beta^e$, the ratio $\xi=\beta/v^q$ has order dividing $e$. In particular it has two-power order, and $\beta=\xi v^q$. Also $d h(v)=H(\alpha)$ for the absolute logarithmic Weil height $h$. Thus

```math
   \deg v\le d<\delta qT,\qquad H(v)\le H(\alpha)< U_\delta/q .
```

Voutier applied to the nontorsion unit $v$ gives $q<(U_\delta/2)\ln^3(3d)$. Combined with $d<\delta qT$ this implies $q=O_\delta(\ln^3(2T))$. Indeed $q^{1/3}\ll_\delta 1+\ln(2T)+\ln q$, and the $\ln q$ term is absorbed for large $q$. These facts also give $d=O_\delta(T\ln^3(2T))$. [Lift and norm along the run](the-longest-failing-run-on-a-squaring-cycle.md#lifting-the-two-ends-of-a-run-together)

## Counting norm generators

At fixed $q$ enumerate the minimal polynomials of $v$ through degree $D=\max(3,\lceil\delta qT\rceil)$ and measure cap $U_\delta/q$. For $U_\delta/q\le1$ the height-sensitive polynomial count bounds the logarithm of their number by

```math
 O\!\left(
 \frac{U_\delta}{q}\ln\!\left(\frac{eq}{U_\delta}\right)
        \frac{D}{\ln D}
       +D^{11/16}\sqrt{\ln(2D)}
 \right).
```

Here $e$ inside the logarithm denotes Euler's number. If $U_\delta/q>1$, only $O_\delta(1)$ choices of $q$ occur; use the fixed-measure count $O_\delta(D/\ln(2D))$ for the log cardinality. In the height-sensitive bound, the factor $q$ in the degree cancels the $1/q$ in the measure. The first term is $O_\delta(T\ln\ln(3T)/\ln(2T))$. The remainder is $O_\delta((T\ln^3(2T))^{11/16}\sqrt{\ln(2T)})$ and is smaller for sufficiently large $T$. [Height-sensitive polynomial count](../../research/lehmer-mahler-measure/counting-polynomials-of-small-log-mahler-measure.md) · [Count at a fixed measure cap](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Each polynomial supplies at most $D$ complex possibilities for $v$. A two-power root of unity in $F$ has order at most $2d$ by the cyclotomic degree formula. The number of choices for $\xi$ for the entire list at this $q$ is therefore $O_\delta(qT)$, since all candidate orders are powers of two. These polynomial factors and the $O_\delta(1+\ln\ln(3T))$ choices of $q$ leave the asserted logarithmic bound. The resulting list is closed under conjugation; at each prime its minimal polynomials have at most as many distinct roots as the list has elements.

More precisely, write $j=[F:\mathbb Q(v)]$. Since $F=\mathbb Q(v,\xi)$, this is a two-power cyclotomic extension degree, possibly one. At fixed $q,j$ the sharper inputs in the count are $\deg v<\delta qT/j$ and $H(v)<U_\delta/(qj)$. Thus the degree times the measure cap is at most $\delta U_\delta T/j^2$. In particular bounded $q$ already gives $O_\delta(T/\ln(2T))$ in the log cardinality when the bound for $q$ is fixed in terms of $\delta$.

At an odd-order endpoint even the twist count can be omitted. Extend the endpoint reduction to the ring of integers of $F$ with values in $\overline{\mathbb F}_p$. Every nonzero element of this residue field has finite order and thus a unique component of odd order. From $\beta=\xi v^q$ the odd-order endpoint is exactly the $`q`$th power of the odd-order component of the reduced $v$. Each reduced norm root yields at most one such endpoint for each $q$.

For $t$ tending to infinity the bound still permits more than $t$ endpoints at a given prime. A strict weighted failure would force at least a constant times $t$ separate long runs at a common odd order on a positive proportion of primes. The catalogue bound leaves that comparison open. [Necessary run counts at one order](the-longest-failing-run-on-a-squaring-cycle.md#a-single-cutoff-that-allows-a-growing-number-of-eigenvalues)
