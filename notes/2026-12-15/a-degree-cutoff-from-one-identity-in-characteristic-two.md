# A degree cutoff from one identity in characteristic two

Fix a rational target $s>1$. At each even degree $d\ge8$ consider the monic irreducible reciprocal integer polynomials $P$ with constant term one, coefficients of magnitude at most $2^{d+1}$, and no root-of-unity quotient between distinct roots. Let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$, with $\Delta_0=1$. Define one bit $e_d$ by
~~~math
 e_d=1\quad\Longleftrightarrow\quad
 \text{some listed } P \text{ of degree }d
 \text{ has }\Delta_{d^2}(P)\le s\Delta_{d^2-1}(P).
~~~
Each bit is a finite rational comparison. Taking an existence indicator preserves an exception even if an even number of polynomials witnesses it. [The finite polynomial list and the reduction at exact degree](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Form the series over the field of two elements
~~~math
                F_s(z)=\sum_{d\ge8,\ d\ {\rm even}} e_d z^{(d+1)^2}.
~~~
**If a nonzero polynomial $Q(z,Y)\in\mathbb F_2[z,Y]$ satisfies $Q(z,F_s(z))=0$ as a formal series, every exceptional degree satisfies**
~~~math
                          (d+1)^2\le \deg_z Q.                           \tag{1}
~~~
Thus one certificate of $z$-degree $h$ reduces the remaining work to the even degrees $8\le d\le\lfloor\sqrt h\rfloor-1$. The degree in $Y$ may be arbitrary.

## Why the odd squares give a cutoff

Christol's theorem makes the coefficients of an algebraic series over $\mathbb F_2$ binary-automatic. Consequently the canonical binary expansions of indices having coefficient one form a regular language. For $F_s$ all these indices are odd squares. [Christol's theorem on algebraic series and automata](https://arxiv.org/abs/1602.00545)

Suppose the language were infinite. Along a sufficiently long accepted word the automaton repeats a state after the leading digit. Splitting the word there gives digit strings $U,V,W$, with $U$ retaining the leading one and $V$ of length $t\ge1$, such that every $UV^jW$ is accepted. Writing out the binary place values gives its integer value as $N_j=A2^{tj}+C$ with fixed rational $A>0,C$. This follows by summing the geometric series for the $j$ repetitions of $V$. Each $N_j$ is an odd square. Therefore
~~~math
 (\sqrt{N_{j+2}}-2^t\sqrt{N_j})(\sqrt{N_{j+2}}+2^t\sqrt{N_j})
                           =(1-2^{2t})C .
~~~
The first factor is an odd integer and so has absolute value at least one. The second tends to infinity, whereas the right side is constant. This contradiction proves that $F_s$ is a polynomial.

If $F_s$ is nonzero, put $m=\deg F_s$ and write $Q=\sum_{i=0}^r A_i(z)Y^i$ with $A_r\ne0$. If $m>\deg_z Q$, the degree of $A_r F_s^r$ is at least $rm$, and every lower term has degree at most $(r-1)m+\deg_z Q<rm$. The highest term could not cancel. This proves (1). Conversely any finite set of exceptional degrees gives the identity $Y-F_s(z)=0$. Thus algebraicity of this particular series is equivalent to finiteness of the exception set, and a supplied equation also bounds its last degree.

## The numerical target

For $s=1001/1000$, the powered-discriminant bound gives $M(P)^2>s$ through $D=10^{19}$. Jensen's inequality and Parseval give $\Delta_{d^2}(P)/\Delta_{d^2-1}(P)\ge M(P)^2$, so all these bits vanish. The next possible degree is $D+2$ and its exponent is $(D+3)^2$. Consequently an identity at this target with
~~~math
            \deg_z Q\le (10^{19}+3)^2-1=10^{38}+6\cdot10^{19}+8
~~~
would certify the strict determinant inequality at every degree. This budget also follows from the first possible exponent alone. For a nonzero series of order greater than $h=\deg_z Q$, the lowest nonzero power of $Y$ in $Q$ would give a unique term of least order after substitution. The odd-square argument gives the cutoff (1) even when earlier coefficients are nonzero. [Degree bound through $10^{19}$](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md) · [Gram bound and its finite error relative to Mahler measure](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For the actual unrestricted degree list, the identity remains to be proved. Any finite prefix, including the known zero prefix at this target, also agrees with a series having one additional exceptional degree arbitrarily far out.
