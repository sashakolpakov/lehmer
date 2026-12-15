# An irreducible family with four off-circle roots and separated neutral arguments

Let $p$ be a prime, put $d=p-1$, and define

~~~math
 P_d(X)=\Phi_p(X)-2(X^{d-1}+X).
~~~

For every $p\ge 101$, this is an irreducible reciprocal unit polynomial with no root-of-unity quotient between distinct roots. Its four roots off the unit circle are a nonreal exterior pair $\alpha,\bar\alpha$ and their reciprocals. Every angular gap between consecutive unit-circle roots is greater than $2\pi/(d-1)$. In particular, the unit-circle roots occupy distinct cells of any regular grid of $d$ angular sectors, with four cells left over. The exterior root in the upper half-plane satisfies $|\sin(\arg\alpha)|>1/2$. The conclusions also hold at $p=23$, as verified below.

Every power of the roots fails the test requiring one conjugate in each closed sector between consecutive roots of $X^d-1$ or $X^d+1$. Indeed $\alpha^j$ and $1/\bar\alpha^j$ share a ray. They could occupy distinct cells only on a grid boundary, which would make $\alpha/\bar\alpha$ a root of unity. The four vacant cells in the test on the unit-circle roots accommodate a genuine additional class. The exterior modulus already gives $M(P_d)>(5/4)^2$ in this example. [Regular-sector determinant bound and its obstruction](a-degree-tail-test-from-angular-moments-and-close-conjugates.md#one-conjugate-per-sector-gives-an-unconditional-cutoff)

## The exterior pair and the angular gaps

Put $N=d-1$, $F(X)=X^2-2X+2$ and $`F^*(X)=X^2F(1/X)=2X^2-2X+1`$. Direct multiplication gives

~~~math
 (X-1)P_d(X)=X^N F(X)-F^*(X).
~~~

Suppose $d\ge20$. On the circle of radius $1/8$ about $a=1+i$ one has $5/4<|z|<8/5$, $|z-\bar a|\ge15/8$, and $`|F^*(z)|<10`$. Thus $|z^N F(z)|\ge (5/4)^N(15/64)>10$, using $15\cdot 5^{19}>640\cdot4^{19}$. Rouché's theorem gives exactly one root $\alpha$ in this disk, counted with multiplicity. At the root the identity gives

~~~math
 |\alpha-a|=\frac{|F^*(\alpha)|}{|\alpha|^N|\alpha-\bar a|}
           <6(4/5)^N.
~~~

The conjugate disk contains $\bar\alpha$. Reciprocity supplies their two distinct interior partners. Moreover $`\mathop{\mathrm{Im}}\alpha>7/8`$ and $|\alpha|<8/5$, which gives the asserted sine bound.

On the unit circle $z=e^{i\theta}$ consider the argument of $`z^N F(z)/F^*(z)`$. Its derivative with respect to $\theta$ is

~~~math
 N-\sum_{b\in\{1+i,1-i\}}\frac{1-|1/\bar b|^2}{|z-1/\bar b|^2}.
~~~

Indeed $`F/F^*`$ is a unit-modulus constant times the reciprocal of the product of the two disk factors $(z-c)/(1-\bar c z)$ for $c=1/\bar b$. The derivative of the argument of each factor is the displayed Poisson kernel. Each kernel is positive, has mean one, and is bounded by $(\sqrt2+1)^2<6$. The argument therefore increases strictly, with derivative below $N$ and total increment $2\pi(N-2)$. There are exactly $N-2$ simple solutions of $`z^N F(z)/F^*(z)=1`$ on the circle. Consecutive solutions, including the last and first in cyclic order, have angular gap greater than $2\pi/N$. One solution is $1$. Removing it leaves the $d-4$ unit-circle roots of $P_d$, preserving the strict gap bound. Together with the four roots above, these exhaust its degree.

## Irreducibility and the exterior quotient

The polynomial is monic and has constant coefficient one. Each monic irreducible factor over the integers has unit constant coefficient. The factor containing $\alpha$ also contains $\bar\alpha$, and its root moduli can have product one only if it contains both interior partners. Any remaining factor is cyclotomic by Kronecker's theorem. Modulo two $P_d=\Phi_p$, whose roots have order exactly $p$. In characteristic two every root of $\Phi_m$ has order the odd part of $m$. Indeed the odd-order roots are separable, and for $m=2^v n$ with $n$ odd and $v\ge1$, the reduction of $\Phi_m$ equals $\Phi_n^{2^{v-1}}$. Thus a cyclotomic divisor of $P_d$ would have degree at least $p-1=d$ and could not coexist with the exterior pair. This proves irreducibility for every prime in the stated range $d\ge20$.

Write $w=\alpha/\bar\alpha$. It cannot equal $i$. Otherwise $\alpha=(1+i)t$ with $t>0$ and the disk bound gives $t>1/2$. At $t=1$ the point is a zero of $F$ and is not a zero of $`F^*`$. At any other such $t$ the root equation would give

~~~math
 ((1+i)t)^N=\frac{(2t-1)(-1+2it)}{2(t-1)(-1+it)}.
~~~

The ratio of imaginary to real parts on the left is $1$ or $-1$ because $N$ is odd. On the right it is $-t/(1+2t^2)$, strictly between $-1$ and $0$.

If $w$ has finite order $m$, then $\varphi(m)\le d^2$ since $w\in\mathbb Q(\alpha,\bar\alpha)$. The elementary bound $\varphi(m)\ge\sqrt{m/2}$ follows by multiplying the prime-power formulas, with only $2^1$ requiring the factor $1/\sqrt2$. Hence $m\le2d^4$. The circular distance in turns between an $`m`$th root distinct from $i$ and $i$ is at least $1/(4m)$. Its chord distance from $i$ is therefore at least $1/m\ge1/(2d^4)$. On the other hand, $a=i\bar a$ gives

~~~math
 |w-i|\le \frac{2|\alpha-a|}{|\alpha|}<10(4/5)^{d-1}<\frac{1}{2d^4}
 \qquad(d\ge100).
~~~

The last comparison at $d=100$ is $20\cdot100^4 4^{99}<5^{99}$. The sequence $d^4(4/5)^{d-1}$ decreases thereafter, since $4\cdot21^4<5\cdot20^4$. Thus $w$ has infinite order. Given any torsion quotient between distinct conjugates, send its numerator to $\alpha$ by Galois transitivity. Its denominator must have modulus $|\alpha|$, leaving only $\bar\alpha$. This excludes all torsion quotients.

## An exact check at degree 22

At $p=23$ the disk, gap and irreducibility arguments above apply. The following PARI/GP calculation checks the remaining torsion assertion directly. The roots of the resultant are all ordered root quotients. The only cyclotomic factor is $y-1$, with multiplicity exactly $d$ from the equal-root pairs.

~~~gp
p=23; d=p-1; P=polcyclo(p,x)-2*(x^(d-1)+x);
F=x^2-2*x+2; Fs=2*x^2-2*x+1;
print([(x-1)*P == x^(d-1)*F-Fs, polisirreducible(P)]);
A=polresultant(P,subst(P,x,y*x),x);
print([poldegree(A),valuation(A,y-1),polcyclofactors(A)]);
~~~

The exact outputs are `[1, 1]` and `[484, 22, [y - 1]]`.
