# One exceptional set for every mask at the original prime width

## A positive result in prime cycles

Use ordinary subset sums of the powers of $x$ in $`\mathbb F_p`$, starting at $1$, with $p$ an $N$-bit prime. For a nonempty set of positions $`I\subseteq\{0,\ldots,N-1\}`$ put $`k=|I|`$ and let $`Y_x(I)`$ count distinct sums on those positions. Write $`u_x(I)`$ for minus the log probability of equality of two independent fair subset sums on $I$. We have $`\ln Y_x(I)\ge u_x(I)`$.

Take **any** positive sequence $`b_N=o(N)`$. Use the following family of multipliers. Allow every monic minimal polynomial $P$ of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H>0$ such that

~~~math
             dH+\sqrt d\le b_N, \qquad H\le \epsilon_N,               \tag{1}
~~~

where $`\epsilon_N\to0`$ is arbitrary. Take all roots $x$ of every such $P$ modulo $p$. Define

~~~math
 Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad
 X=dZL,\quad M=dZ\sqrt L,\quad n=\lceil dZ^4 L^2\rceil.
~~~

Write $`J_P(n)`$ for the log volume of the first $n$ coefficient shifts of $P$ minus $nH$.

**Theorem.** Outside a fraction tending to zero of the $N$-bit primes, the following hold simultaneously for every such $P,x,I$. For fixed $A,C>0$,

~~~math
   \boxed{\displaystyle
     J_P(n)\le C X,\qquad N\le A M
        \quad\Longrightarrow\quad
      \ln Y_x(I)\ge u_x(I)\ge c_{A,C}\, k }                           \tag{2}
~~~

for some $`c_{A,C}>0`$. If $N=o(M)$ in the same range then

~~~math
             \boxed{\displaystyle
                \ln Y_x(I)\ge u_x(I)\ge(\ln2-o(1))\,k.}              \tag{3}
~~~

In particular $N=o(M)$ can mean $`N\le a_N M`$ for any prescribed $`a_N\to0`$. One may require $x$ to have order at least $N$, but no order assumption is needed here.

The determinant hypothesis in (2) holds under either a bounded [normalized Abel sum](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant) or the bound $`\ln d-\ln|\mathop{\mathrm{disc}}P|/d=O(ZL)`$ by the [evaluation row estimate](the-angular-correction-from-crowded-arcs.md#two-bounds-from-the-discriminant). In particular, for $d\le B N$ with fixed $B$ and $`H\le\epsilon_N`$ the first inequality of (1) is automatic with $`b_N=BN\epsilon_N+\sqrt{BN}`$. These statements concern every reduction that exists. They need no distribution theorem for the primes with a root.

## Transferring the collision count

Here is the estimate behind (2) and (3). For the transfer alone keep just $`dH+\sqrt d\le b_N`$ from (1). If $\alpha$ is a complex root of $P$, then outside one exceptional set of primes,

~~~math
         0\le u_\alpha(I)-u_x(I)=o(k)                                \tag{4}
~~~

uniformly in all the indicated polynomials, their reductions and all nonempty masks. The exceptional fraction can be taken at most $O(\exp(-\sqrt N))$. For any fixed positive tolerance in place of the $o(1)$ per bit, the exceptional fraction is exponentially small in $N$.

First there are at most $`\exp(O(b_N+\ln N))`$ polynomials in this family. Indeed $`d\le b_N^2`$ and at fixed degree apply [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) with measure bound $`\exp(b_N/d)`$. Their bound has logarithm $`O(b_N+\sqrt d)`$ for sufficiently large $d$. For the finitely many smaller degrees the coefficient bound $`2^d\exp(b_N/d)`$ suffices.

For a signed polynomial $f$ of width $N$ with coefficients $0,1,-1$ let $w(f)$ be the number of nonzero coefficients. For either reading $z=x,\alpha$, independence at each position gives

~~~math
    2^k e^{-u_z(I)}=
       \sum_{\substack{\mathop{\mathrm{supp}} f\subseteq I\\ f(z)=0}}
                          2^{-w(f)}.                                \tag{5}
~~~

Indeed the digit difference is zero with probability $1/2$ and each sign has probability $1/4$. All terms at $\alpha$ survive reduction. Every additional term satisfies $P\nmid f$ over the integers and $`p\mid\mathop{\mathrm{Res}}(P,f)`$. Its nonzero resultant has log absolute value at most

~~~math
                 d\ln N+NH=O(N^3)
~~~

by evaluating at all conjugates, since $`b_N=o(N)`$. Thus each pair $(P,f)$ with $P\nmid f$ can occur at only polynomially many $N$-bit primes, even counting all possible roots together.

Sum the weights of such pairs over the full word. For a prime $p$ let

~~~math
       B_p=\sum_P\sum_{\substack{\deg f\lt N,\ P\nmid f
                        \\ p\mid\mathop{\mathrm{Res}}(P,f)}} 2^{-w(f)},
~~~

with the inner sum always restricted to signed polynomials. The total weight of all signed polynomials is $(1+1/2+1/2)^N=2^N$. Consequently

~~~math
     \sum_{p\text{ of }N\text{ bits}} B_p
                  \le 2^N\exp(O(b_N+\ln N)).                         \tag{6}
~~~

For each fixed $p$ this one nonnegative number bounds the extra weight in (5) for **every** mask, polynomial and reading.

There are $\asymp 2^N/N$ primes in the dyadic interval by the prime number theorem. By (6), except on a fraction at most $e^{-\sqrt N}$ we have $`\ln(1+B_p)\le C_0(b_N+\sqrt N+\ln N)`$ for a sufficiently large absolute constant $`C_0`$. Since the term $f=0$ contributes one to (5), this bounds $`u_\alpha(I)-u_x(I)`$ by the same quantity. It gives (4) when $k\ge N/10$.

For $`k<N/10`$ exclude every prime receiving even one additional signed polynomial of weight at most $N/10$. With $h(t)=-t\ln t-(1-t)\ln(1-t)$ the number of such polynomials before testing the resultant is at most

~~~math
       \sum_{j\le N/10}\binom Nj 2^j
             \le \exp\big(N(h(1/10)+(\ln2)/10)\big).
~~~

The exponent per position is strictly less than $\ln2$. Multiplying by the family size and the polynomial divisor bound still leaves exponentially small prime density. At all remaining primes equality in (4) holds with zero error on these masks. Replacing $\sqrt N$ in the Markov threshold by any sufficiently small fixed multiple of $N$ proves the assertion with fixed tolerance. This proves (4).

Apply [the complex mask bound (3)](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#the-positive-rate) to $P$. The collision probability is at most the largest atom. Equation (4) gives (2) and (3), decreasing the positive constant in (2) if necessary. All choices of the prime exceptional set were made before applying the complex estimate.

## What a slow multiplier would have to avoid

Consider multipliers at the remaining primes with $`u_x(\{0,\ldots,N-1\})=o(N)`$. For every fixed $C$ and every lift in (1) with $`J_P(n)\le C X`$, one must have $M=o(N)$, uniformly over those lifts. Otherwise (2) supplies a fixed positive rate on a subsequence. Equivalently for any sequence of these lifts,

~~~math
               \frac{N}{dZ\sqrt L}\longrightarrow\infty .
~~~

This leaves open lifts whose degrees are small relative to $N/(Z\sqrt L)$, lifts with unbounded $`J_P(n)/X`$, and, for an arbitrarily prescribed family, multipliers having no lift in that family.

For multipliers of order at least $N$ we can arrange that the family contains a lift of **every** multiplier with $`u_x(\{0,\ldots,N-1\})\le a_N N`$ for any given $`a_N\to0`$. Indeed the [individual-prime bound (2)](a-degree-constraint-on-every-slow-prime-cycle.md#the-polynomial-at-the-given-prime) supplies a lift of degree at most $N$ and $`H\le C a_N`$ for an absolute $C$. Use $`\epsilon_N=C a_N`$ and $`b_N=C a_N N+\sqrt N`$ in (1). The remaining restrictions on degree and determinant still allow slow multipliers, so a uniform exponential lower bound is missing.
