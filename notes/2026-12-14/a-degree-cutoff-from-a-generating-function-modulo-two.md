# A finite degree cutoff from one generating-function identity modulo two

At each even degree $d\ge8$ take the monic reciprocal irreducible integer polynomials with coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient between distinct roots. For such a polynomial let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where $\Delta_k$ is the Gram determinant of its first $k$ coefficient shifts. The target is one $\epsilon>0$ with $R(P)\ge1+\epsilon$ throughout this list. Each degree can be checked with integer arithmetic. [Determinant reduction and finite tests](what-is-finite-in-the-determinant-gap.md)

There is a degree series $S(z)$ over the field with two elements with the following property. **Any proved nonzero polynomial identity $Q(z,S(z))=0$ gives the explicit cutoff $D=\deg_z Q$.** The degree of $Q$ in its second variable can be arbitrarily large. For the unrestricted series the known coefficients through degree 55 give $S(z)\equiv z^8\pmod{z^{56}}$. A global identity of $z$-degree at most 55 would give $R(P)\ge4/3$ in every degree. Establishing an identity of any finite degree for the unrestricted series is open.

## What the coefficients count

Put $C_d=\max_P\lceil1/(R(P)-1)\rceil$ at degree $d$, assigning zero to an empty list. Let $B_n=\max(1,C_1,\ldots,C_n)$ and $B_0=1$. Put $s_n=1$ when $\lfloor\log_2 B_n\rfloor>\lfloor\log_2 B_{n-1}\rfloor$, and put $s_n=0$ otherwise. In particular a degree at which several powers of two are crossed contributes one. Define

```math
 S(z)=\sum_{n\ge1}s_nz^n\in\mathbb F_2[[z]].
```

Since $R(P)\ge M(P)^2$, Voutier's estimate gives $B_N=O((\log(2N))^3)$. Each marked degree increases the integer $\lfloor\log_2 B_n\rfloor$ by at least one, so there are only $O(\log\log(3N))$ marked degrees through $N$. Infinitely many marks are consistent with this estimate alone. At a mark $n$ one has $C_n=B_n$. [Voutier's explicit bound](https://arxiv.org/abs/1211.3110) · [Deduction for the Gram ratio](what-is-finite-in-the-determinant-gap.md)

## Why an algebraic series has to terminate

Suppose there are infinitely many marks and $S$ is algebraic. Choose a polynomial relation $A(z,S)=0$ irreducible over $\mathbb F_2(z)$ after clearing denominators. Set $a=\deg_z A$ and $b=\deg_Y A\ge1$. At successive marked degrees $u<v$, truncate $S$ through $u$ to get a polynomial $P_u$. Then

```math
 0\ne A(z,P_u)\equiv A(z,S)=0\pmod{z^v},
 \qquad v\le\deg A(z,P_u)\le a+bu .
```

Indeed if $A(z,P_u)=0$, irreducibility forces $A$ to be linear in $Y$ with unique root $P_u$, contrary to the later marks. Thus the successive marked indices grow at most geometrically: from the first index onward $v\le(a+b+1)u$. Through the $`j`$th marked index $n_j$ there are $j$ marks and $\log n_j=O(j)$, contradicting $j=O(\log\log(3n_j))$. This proves polynomiality. The same argument works over any field for an algebraic series having $o(\log N)$ nonzero coefficients through $N$. At order $\log N$ the conclusion fails: $U=\sum_{j\ge0}z^{2^j}$ satisfies $U^2+U+z=0$ over $\mathbb F_2$.

Now take the originally supplied $Q$, which need not be irreducible, and put $D=\deg_z Q$. A polynomial root of degree $m>D$ is impossible. The nonzero term with the highest power of $Y$ would have strictly greater $z$-degree after substitution than every lower power. Thus all marks occur through $D$. If $h=\lfloor\log_2 B_D\rfloor$ then every $B_n\le2^{h+1}-1$. In particular the finite calculation gives

```math
                  R(P)\ge1+\frac1{2^{h+1}-1}
                  \qquad\text{in every admissible degree}.
```

Factoring $Q$ over $\mathbb F_2(z)$ can reduce the work further. List its polynomial roots whose coefficients agree with the known prefix. All possible marked degrees lie in the union of their supports. It suffices to compute the $C_d$ at degrees in that union, since the final tier is reached at a mark, or equals the initial tier zero. If only one nonzero polynomial root remains, the single $C_d$ at its highest exponent determines the final tier. Conversely, a uniform positive margin makes $S$ a polynomial, so it satisfies a linear equation. This identifies the content of the missing identity. Fitting finitely many coefficients does not prove it.

## A rational diagonal would give a computable cutoff

Another form of certificate is a fixed multivariate rational function $P(\mathbf x)/Q(\mathbf x)$ over $\mathbb F_2$, with $Q(\mathbf 0)=1$, whose diagonal $\sum_n c_{n,\ldots,n} z^n$ is $S$, where the $c$ are its Taylor coefficients at the origin. A direct bound from such a representation is

```math
 n<2^{V-1}\quad\text{at every mark},\qquad
 V=\prod_{i=1}^k\bigl(1+\max(\deg_{x_i}P,\deg_{x_i}Q)\bigr).
```

For $j=0,1$, let $\Lambda_j$ keep the coefficients with every coordinate exponent congruent to $j$ modulo two, and replace each exponent $2t+j$ by $t$. Squaring in characteristic two gives $\Lambda_j(P/Q)=\Lambda_j(PQ)/Q$. All successor numerators remain in the same coordinate degree bounds. There are finitely many possible numerators and their span has dimension at most $V$. Diagonals commute with these two sections. [Rowland and Yassawi on rational diagonals and Cartier sections](https://www.numdam.org/item/JTNB_2015__27_1_245_0/)

For completeness these sections give a finite automaton for the coefficients. Read binary digits from least significant to most significant, applying the corresponding section, then take the constant coefficient of the final state. Restrict to positive canonical inputs by requiring the last digit to be one. If infinitely many integer inputs are accepted, a sufficiently long accepted word has a repeated state before its last digit. Repeating the intervening nonempty loop gives accepted inputs of every length in an infinite arithmetic progression of lengths. This gives at least a constant times $\log N$ distinct marks through $N$, contrary to the arithmetic estimate. Hence $S$ is a polynomial. If its largest exponent is $m\ge1$, apply sections following the binary digits of $m$. The resulting polynomials, starting with $S$ and ending with a nonzero constant, have the distinct degrees $\lfloor m/2^i\rfloor$. They are linearly independent, whence $\lfloor\log_2 m\rfloor+2\le V$. One can use the dimension of the actual span of reachable numerators in place of $V$. No rational diagonal for the full degree series is known here.

## The known prefix and an infinite class where the identity holds

The exhaustive low-degree measure census gives $M(P)>7/6$ for every admissible $P$ through degree 55. Since $(7/6)^2>4/3$, this gives $B_{55}\le3$. At degree eight take $P=X^8-X^5-X^4-X^3+1$. It is the irreducible noncyclotomic factor of $X^{11}(X^3-X-1)-(1-X^2-X^3)$, with its unique exterior conjugate real and positive. Carrying either member of a putative torsion-quotient pair to this conjugate rules out such a pair. Its ratio is

```math
            R(P)=6699930380939695/3764070142747764<2.
```

Thus the first tier change is at degree eight and there is no second one through degree 55. Since the degree-ten Lehmer polynomial has $R<3/2$, one also has $B_{55}=3$. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Census thresholds and checks](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Degree-ten determinant](what-is-finite-in-the-determinant-gap.md#exact-check-at-the-degree-ten-example)

For all noncyclotomic factors of Pisot shifts $`X^n A\pm A^*`$ with $n\ge3$, the proved minimum of $R$ exceeds $4/3$ and the degree-eight example belongs to the family. Its series on the same degree list therefore equals $z^8$ in all degrees. The generating function for the sharper threshold $R\le(61/50)^2$ in that family counts the two degrees 10 and 18. A single unrestricted degree above 55 with $R<4/3$ would change the first series away from $z^8$; the existence of any finite cutoff would still allow later marks. [Exact family minimum, census and verification](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

```gp
A=x^3-x-1; P=x^8-x^5-x^4-x^3+1;
if(x^11*A-polrecip(A)!=(x-1)*(x+1)*(x^4+1)*P || !polisirreducible(P),error("factor"));
G=matrix(64,64,i,j,polcoef(P^2,8+i-j));
if(matdet(G)/matdet(G[1..63,1..63])!=6699930380939695/3764070142747764,error("ratio"));
```
