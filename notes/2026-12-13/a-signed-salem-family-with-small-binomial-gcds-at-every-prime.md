# A signed Salem family with small binomial gcds at every prime

There are marked signed collisions of unbounded degree for which every auxiliary prime sees few equal products of residue roots and every binomial of linear span has a gcd of sublinear degree. At least two ninths of the original positions have distinct subset sums throughout this family. For every index $N\ge10$ the fraction rises to one third.

Put $B=X^3-X-1$, $C=X^3 B(1/X)=1-X^2-X^3$, and $Q_N=X^N B-C$ for integers $N\ge8$. Let $P_N$ be the minimal polynomial of the unique real root $\beta_N>1$ of $Q_N$, and put $d=\deg P_N$. For every rational prime $\ell$, write $A$ for the distinct roots of $\overline P_N$ in $\overline{\mathbb F}_\ell$. Then

```math
 \#\{(u,v,w,z)\in A^4:uv=wz\}\le 7d^2.
\tag{1}
```

For every $c\in\overline{\mathbb F}_\ell^\times$ and every $m\ge1$ one also has, counting the full gcd with multiplicities,

```math
 \deg\gcd(\overline P_N,X^m-c)
 \le 6+\frac{1+\sqrt{1+24m'}}2
 \le 7+\sqrt{6m},\qquad m'=m/\ell^{v_\ell(m)}.
\tag{2}
```

Thus for fixed $K$ and $m\le Kd$, even the maximum binomial gcd fraction over **all primes and all scalars** tends to zero. The product count divided by $d^3$ tends to zero uniformly as well. These bounds describe which signed inputs the residue product criterion can detect. [Residue product criterion](multiplicative-coincidences-among-residue-roots-force-binary-growth.md)

## At most six ordered pairs for each product other than one

Work over the algebraic closure of any prime field. Since $B+C=-X(X+1)$ and $B(0)=B(-1)=-1$, the two cubics are coprime in every characteristic. Each root $u$ of $Q_N$ is nonzero and satisfies $u^N=R(u)$ for $R=C/B$.

Fix $t\ne0$. If $uv=t$, then $R(u)R(t/u)=t^N$. After clearing denominators and multiplying by $u^3$ this is a polynomial equation in $u$ of degree at most six. It can be an identity only for $t=1$. Indeed $R(1/Y)=1/R(Y)$, so an identity would give $R(tY)=t^N R(Y)$. Scaling by $t$ then preserves the poles of $R$, with their multiplicities. Hence $B(tY)=t^3 B(Y)$. Comparison of the constant and linear coefficients gives $t^3=1$ and $t=t^3$, so $t=1$.

Write $`r_t=\#\{(u,v)\in A^2:uv=t\}`$. We have $r_t\le6$ for $t\ne1$, $r_1\le|A|$, and $\sum_t r_t=|A|^2$. This gives (1).

The distinct roots of $X^m-c$ form a coset of the group of $m'$-th roots of unity. Products of two elements of this coset occupy at most $m'$ places. If it contains $g$ elements of $A$, their $g^2$ ordered pairs therefore satisfy $g^2\le g+6m'$.

To include repeated roots, take the polynomial identity

```math
 XB Q_N'-(N B+XB')Q_N=(N B+XB')C-XBC'.
```

The right side has degree at most six. Its constant coefficient is $-N$. When $N=0$ in the field, its linear coefficient is $-1$. In every characteristic the right side is nonzero, and a root of $Q_N$ of multiplicity $e$ occurs in it at least $e-1$ times. Consequently the sum of excess multiplicities, even for the whole $Q_N$, is at most six. Adding six to the bound for $g$ proves (2). Both local estimates apply to any monic factor of $Q_N$ with its own degree in (1).

## The real root gives a uniform selection

Let $\theta$ be the real root of $B$ greater than one. Its two remaining roots are complex conjugates of modulus $\theta^{-1/2}<1$. On the unit circle $|C|=|B|>0$. For $0\le s<1$, Rouché's theorem gives $X^N B-sC$ exactly $N+2$ roots inside the circle. Continuity of the roots gives $Q_N$ at most one exterior root, counted with multiplicity. On the real axis,

```math
 6^{11} Q_8(7/6)=-13481789,\qquad
 Q_N(7/6)\le Q_8(7/6)<0,\qquad Q_N(\theta)=-C(\theta)>0.
```

The middle inequality uses $B(7/6)<0$. This proves $7/6<\beta_N<\theta$ for every $N\ge8$. Reciprocity up to sign gives the unique interior root $\beta_N^{-1}$. The polynomial $P_N$ is a unit polynomial, so its roots include this interior root by the product formula. Its remaining roots are on the circle. In particular $M(P_N)=\beta_N$. At $N=8$, $Q_8=(X-1)(X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1)$. This is the classical Salem construction from the smallest Pisot number. [Smyth, *Seventy years of Salem numbers*, §3.1](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf)

The roots $\beta_N$ are strictly increasing because $Q_{N+1}(\beta_N)=(\beta_N-1)\beta_N^N B(\beta_N)<0$. Since $B(\beta_N)=C(\beta_N)\beta_N^{-N}\to0$, they tend to $\theta$. All conjugates have modulus at most $\theta$, so a bound on the degree would bound every coefficient and allow only finitely many such roots. Hence $d\to\infty$.

At width $a$, select the positions below $a$ congruent to $0$ or $4$ modulo $9$. Put $r=27/23$. Direct evaluation gives $23^{11}Q_8(r)=-9575017788404$ and $23^9(r^9-r^5-2)=7879678274$. Hence $\beta=\beta_N\ge\beta_8>r$, and $\beta^9>\beta^5+2$ since $x^9-x^5$ increases for $x>1$. At either type of selected site, the sum of all preceding selected powers divided by the power at that site is bounded above by

```math
 \frac{\beta^{-4}+\beta^{-9}}{1-\beta^{-9}}
 =\frac{\beta^5+1}{\beta^9-1}<1.
```

Indeed the two alternating gaps are four and five, and a preceding gap of four gives the larger geometric series. Each selected power exceeds the sum of its predecessors, so the largest differing site distinguishes any two subset sums. Every full block of nine contributes two positions. A final block of length one through four contributes one, and a final block of length five through eight contributes two. Thus at least $2a/9$ positions are retained.

For $N\ge10$, let $u=\sqrt[3]{2}$. Then $Q_{10}(u)=1+8u-7u^2$ has norm $1+2\cdot8^3+4(-7)^3-6\cdot8(-7)=-11$ in $\mathbb Q(u)$. Its other two conjugates have positive product, so $Q_{10}(u)<0$. The unique exterior root gives $\beta_N\ge\beta_{10}>u$. Selecting every third position produces $\lceil a/3\rceil$ powers with the same strict domination, since $\beta_N^3>2$.

To see these selections at an original prime $q$, put $a=\lfloor\log_2\lceil\log_2 q\rceil\rfloor\ge6$ and suppose a root of $P_N$ modulo $q$ marks a collision on the list, so $d<a$. For every signed polynomial $S$ of degree below $a$ with $S(\beta_N)\ne0$,

```math
 0<|\mathop{\mathrm{Norm}}(S(\beta_N))|
 \le a^d M(P_N)^{a-1}<(2a)^a
 \le 2^{a^2}<2^{2^a-1}\lt q.
```

Thus a signed relation at the marked root would also hold at $\beta_N$. The selected positions have distinct sums in the original prime field.

Each fixed $N$ occurs on actual prime inputs. The polynomial $Q_N$ itself has coefficients in $`\{-1,0,1\}`$ and degree $N+3$. Completely split primes in the splitting field of $P_N$ have positive density. If $q\in[Y,2Y]$ admits a root of order below $\lceil\log_2 q\rceil$, then $q$ divides the product of the nonzero integers $`|\mathop{\mathrm{Norm}}(\beta_N^j-1)|`$ for $1\le j\le\lceil\log_2(2Y)\rceil$. Their product has logarithm $O_N((\ln Y)^2)$. Thus only $O_N(\ln Y)$ primes in the interval can have such a root. At the remaining split primes the short width eventually exceeds $N+3$ and includes the signed collision. [Prime witnesses from a fixed unit](when-one-prime-certifies-a-failure-of-the-three-doubling-rate.md#prime-witnesses-from-one-fixed-unit)

An intersection estimate bounds the gcd with every polynomial of at most five terms and linear span. The six-term defining relation catches the whole Salem factor, giving the exact threshold in the number of terms for this family. The existence of a uniform positive fraction for arbitrary marked factors with small binomial gcds and small residue product counts remains open. [Sparse gcds throughout this family](which-sparse-tests-can-detect-the-plastic-number-salem-family.md)
