# Additive energy of the scalar roots of a signed relation

Let $F\in\mathbb Z[T]$ be monic of degree $d\ge1$ with all coefficients in $\{-1,0,1\}$. At each odd prime $p$, take any set $A_p$ of distinct roots of $F$ in $\mathbb F_p$. Write $4\cdot A=\{4a:a\in A\}$ and let

~~~math
 E(A,4\cdot A)=\#\{(a,b,c,e)\in A^4:a-b=4(c-e)\}.
~~~

If $s$ is the degree of the squarefree part of $F$, then

~~~math
 \sum_{p\text{ odd}}\big(E(A_p,4\cdot A_p)-|A_p|^2\big)\ln p
 \ \le\ s^2(s-1)^2\ln20.                                      \tag{1}
~~~

In particular the bound holds at each individual prime, including any prime dividing the discriminant of the squarefree part of $F$. If $\ln p>s^2(s-1)^2\ln20$, *every* sum $a+4b$ with $a,b\in A_p$ is distinct. At smaller primes (1) gives

~~~math
 |A_p+4\cdot A_p|\ \ge\
 \frac{|A_p|^4}{|A_p|^2+s^2(s-1)^2\ln20/\ln p}                 \tag{2}
~~~

for nonempty $A_p$, by Cauchy–Schwarz applied to the representation counts of the sumset.

## An integral determinant for the nontrivial quadruples

Every complex root of $F$ has modulus strictly below two, by comparing its leading monomial with the sum of the lower monomials. If $\gamma\ne\eta$ are roots, then $\gamma-\eta$ is a nonzero algebraic integer. Some embedding of the splitting field has $|\sigma(\gamma-\eta)|\ge1$, by the norm. At that embedding $|\sigma(\alpha-\beta)|<4$ for any two roots. Thus no two pairs of distinct roots satisfy $\alpha-\beta=4(\gamma-\eta)$ in characteristic zero.

Let $P$ be the monic squarefree part of $F$ over $\mathbb Q$. It is integral. Factoring $F$ over $\mathbb Z$ shows that $P$ has exactly the same distinct scalar roots as $F$ modulo every $p$. For $s=1$ there are no nontrivial quadruples and (1) follows. For $s\ge2$ use the ring

~~~math
 B=\mathbb Z[X,Y]\big/\left(P(X),\frac{P(Y)-P(X)}{Y-X}\right).
~~~

The two successive monic equations make $B$ free of rank $s(s-1)$ over $\mathbb Z$. Over $\mathbb C$ the evaluations at ordered distinct root pairs identify it with a product of $s(s-1)$ copies of $\mathbb C$. On the free ring $B\otimes_{\mathbb Z}B$, take the determinant $D$ of multiplication by $U=X_1-Y_1-4(X_2-Y_2)$. Each complex eigenvalue of this multiplication has absolute value strictly between zero and $20$. Hence

~~~math
 1\ \le\ |D|\ \le\ 20^{s^2(s-1)^2}.
~~~

Fix an odd prime. A solution $a-b=4(c-e)$ is either diagonal in both pairs, or has $a\ne b$ and $c\ne e$. Each solution of the latter kind in $A_p$ gives a scalar evaluation of $(B\otimes B)\otimes\mathbb F_p$ killing $U$. Indeed each divided difference vanishes on two distinct scalar roots. Different tuples give distinct maximal ideals. The Chinese remainder theorem therefore gives a simultaneous surjection of the quotient by $U$ onto one copy of $\mathbb F_p$ per such tuple. The quotient is the cokernel of multiplication by $U$ modulo $p$. Its dimension is at least the number of tuples. Smith normal form bounds this dimension above by $v_p(D)$. Subtract the $|A_p|^2$ solutions diagonal in both pairs and sum over primes to obtain (1).

## Exact first reaching width when the scalar roots have a small sumset

For $x\in\mathbb F_p^\times$, let $S_j(x)$ be the set of binary subset sums of $1,x,\ldots,x^{j-1}$. Choose a shortest monic signed relation $F(x)=0\pmod p$, with degree $d$. Such a relation exists by the pigeonhole principle. The first $d$ binary places are independent, since equality of distinct words in those places gives a signed relation of degree at most $d-1$. Thus $|S_j(x)|=2^j$ for $j\le d$.

Suppose there is a set $A$ of roots of $F$ modulo $p$ with, for some $0<\theta\le1$ and $K\ge1$,

~~~math
 |A|\ge\theta d,\qquad |A|\ge2K,\qquad |A+4\cdot A|\le K|A|.
~~~

Then

~~~math
 d\ \ge\ \frac{\theta^3\ln p}{2K\ln20}.                        \tag{3}
~~~

Indeed the energy is at least $|A|^3/K$. Subtracting the diagonal leaves at least $|A|^3/(2K)$. Apply (1) at $p$ with $s\le d$. In particular, for any fixed $0<\delta<\theta^3\ln2/(2K\ln20)$, the first width at which $|S_j(x)|\ge p^\delta$ is **exactly** $\lceil\delta\log_2p\rceil$ at all sufficiently large primes satisfying the hypotheses. The rounding follows from the strict inequality in the choice of $\delta$. This applies irrespective of the multiplicative order of $x$ or the splitting type at $p$.

For example, a cyclic arithmetic progression of $m$ distinct roots, with arbitrary nonzero step, has $|A+4\cdot A|\le5m-4$. If $m\ge10$ and $m\ge\theta d$, (3) applies with $K=5$. More generally, suppose an arithmetic progression of length $L$ contains $m>0$ roots of a shortest relation. Its intersections with the root set satisfy

~~~math
 m\ \le\ \max\left\{\sqrt{10L},\ d\left(\frac{10L\ln20}{\ln p}\right)^{1/4}\right\}.
~~~

Indeed the sumset of these roots with four times themselves has size at most $5L$. By (2), $m^4\le5L(m^2+d^4\ln20/\ln p)$. At a sequence of marks with $n=\lceil\log_2 p\rceil$ and $\ln|S_n(x)|/n\to0$, one has $d=o(\ln p)$ since $d\le n$ and the first $d$ places are independent. If additionally $d\to\infty$, the displayed estimate gives $o(d)$ roots in **every** progression of length $O(d)$, uniformly in its step. A shortest relation can still have few scalar roots or have a large sumset at the marked prime. The criterion leaves the growth estimate open in those cases.
