# Finite gcd cases for two separated polynomial blocks

Consider two equations $X^N=R(X)$ and $X^m=S(X)$ over an algebraically closed field of any characteristic. The reduced numerators and denominators of $R,S$ have degrees at most $a,b$, respectively. Assume $R$ has a zero or pole away from zero and infinity, $N>a$, $1\le m\le CN$, and the second equation is not an identity. Count common nonzero roots with their gcd multiplicities, and denote their number by $g$. A positive fraction of $N$ can occur in only **finitely many types of identities**, independently of the coefficients, exponents and field.

More precisely, set $L=\lceil\sqrt N\rceil$, $F=X^N/R$ and $G=X^m/S$, with $R,S$ nonzero. Either

```math
 g\le N/L+a(CL+1)+bL,
```

or there are integers $r,s,h$ satisfying

```math
 1\le r\le a,\quad 0<|s|\le b,\quad \gcd(r,|s|)=1,\quad
 h=rm-sN,\quad |h|\le 2ab,\qquad S^r=X^h R^s.                 \tag{1}
```

Whenever (1) holds, the full gcd degree is exactly $g=\deg(F)/r$, where the degree of a reduced rational function is the larger of its numerator and denominator degrees. Thus for fixed $a,b,C$ every gcd exceeding the square-root bound has relative size at least $(1-a/N)/a$. For $N>2ab$ only positive $s$ occur. The restriction that $R$ have a zero or pole away from zero and infinity excludes scalar multiples of monomials, for which two periods may have a gcd of arbitrary intermediate size.

## Deriving the finite list

The pigeonhole principle applied to the fractional parts of $jm/N$ for $0\le j\le L$ gives integers $1\le v\le L$ and $u$ with $|uN+vm|\le N/L$ and $|u|\le Cv+1$. Away from zero the gcd of the original equations is supported where $R,S$ are finite and nonzero. In the quotient by this gcd one has $F=G=1$, including along repeated roots. Consequently it divides the numerator of

```math
 F^u G^v-1 = X^{uN+vm}R^{-u} S^{-v}-1
```

whenever this function is nonzero. The numerator has degree at most $|uN+vm|+a|u|+bv$. This proves the square-root bound.

If the function is identically zero, put $t=\gcd(|u|,v)$, $r=v/t$, $s=-u/t$. Then $G^r/F^s$ is a constant root of unity. If there is a common point the constant equals one. If $s=0$, this would give $G=1$ identically, already excluded. At a nonzero finite zero or pole of $R$, equality of orders gives $r\mathop{\mathrm{ord}}(S)=s\mathop{\mathrm{ord}}(R)$. Coprimality gives $r\le a$ and $|s|\le b$. Taking orders at zero in $S^r=X^{rm-sN}R^s$ bounds $|rm-sN|$ by $rb+|s|a\le 2ab$.

Conversely, under (1) choose integers $i,j$ with $ri+sj=1$. Then $W=F^iG^j$ satisfies $F=W^r$ and $G=W^s$. The common points are exactly the preimages of $1$ under $W$. At each such point the lesser of the two vanishing orders is the vanishing order of $W-1$. In positive characteristic at least one of $r,s$ is prime to the characteristic, and in characteristic zero both powers preserve the order of vanishing. Since $N>a$, the values of $F$ at zero and infinity are zero and infinity, so no such preimage is lost there. The gcd degree is therefore $\deg W=\deg F/r$, with $N-a\le\deg F\le N+a$.

The square-root scale can be attained. In characteristic three take $q=3^j$, $j\ge1$, $N=q^2$, $m=q$, $R=X-1$ and $S=X+1$. Each root of $X^q=X+1$ satisfies $X^{q^2}=X+2=X-1$ by Frobenius. The former polynomial has $q$ distinct nonzero roots, hence $g=q=\sqrt N$. Identity (1) is impossible since the two finite nonzero zeros of $R,S$ differ.

## The signed Salem family

For $B=X^3-X-1$, $D=1-X^2-X^3$ and $R=D/B$, the cubics stay coprime and $B$ has a simple nonzero root in every characteristic. At this pole of $R$ the argument above forces $r=1$. Thus every gcd beyond the square-root bound comes from $S=X^hR^s$, $m=sN+h$. Here the reduced numerator or denominator has degree $|h|+3|s|$, so $|h|+3|s|\le b$. Every one of these tests catches the whole polynomial $X^NB-D$ with all multiplicities. For example, for $b=3$ and $N$ sufficiently large the only nontrivial such test is $m=N$ and $S=R$ itself. [Coprimality, simple poles and the signed family](which-sparse-tests-can-detect-the-plastic-number-salem-family.md)

The ordinary cyclotomic factors in characteristic zero have a separate, classical finite classification. Gross, Hironaka and McMullen identify $(X^NB-D)/(X-1)$ with the Coxeter polynomial of $E_{N+2}$. For $N\ge8$, the only additional possible cyclotomic orders are $2,3,5,8,12,18,30$, occurring respectively at $N\equiv1,1,2,3,4,5,6$ modulo those orders. Their classification gives a Salem factor of degree between $N-13$ and $N+2$. On original prime lists marked by this factor, two positions per nine already have distinct subset sums, increasing to one per three for $N\ge10$. [Gross, Hironaka and McMullen, Theorem 1.1 and Corollary 1.3](https://people.math.harvard.edu/~ctm/papers/home/text/papers/en/en.pdf) · [Selections on the original list](a-signed-salem-family-with-small-binomial-gcds-at-every-prime.md)

The finite list (1) classifies comparisons of two bounded-width pairs of blocks. To obtain a positive fraction on every marked input by this route still requires a bound on the block widths of a sufficient relation, or a positive estimate for the inputs outside that class. [Positive estimate from a signed collision in two intervals](../2026-12-11/what-an-actual-binary-collision-in-two-short-intervals-forces.md)
