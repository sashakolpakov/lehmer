# A degree cutoff from the content of one resultant

There is a fixed-margin class whose degree tail is decided by one integer gcd. Use the admissible degree list for the Gram determinant ratio: $P$ is monic, irreducible and reciprocal of even degree $d\ge8$, its coefficients have magnitude at most $2^{d+1}$, and distinct roots have nontorsion quotient. Write $\alpha_1,\ldots,\alpha_d$ for its roots and $H=\ln M(P)$. At a positive integer $b$ put $\beta_i=\alpha_i^b-1$, and form

~~~math
 Z_b(U,V)=\prod_{i,j=1}^d (U\beta_i-V\beta_j),\qquad C_b=\mathop{\rm cont}(Z_b).
~~~

The content is the positive gcd of the coefficients. The polynomial has integer coefficients by Galois invariance and integrality. It is nonzero since each $\beta_i\ne0$. For an exact calculation put $f_b(X)=\mathop{\rm Res}_T(P(T),X+1-T^b)$. The resultant in $X$ of $U^d f_b(X/U)$ and $V^d f_b(X/V)$ gives $Z_b$.

Put $m=\lceil\sqrt{\lceil\log_2 d\rceil}\rceil$. **If $C_1\ge2^{dm}$, then $R_k(P)>6/5$ for every $k\ge1$.** In degrees $d>16$ one inequality excludes the whole tail. In degrees $8,10,12,14,16$ the published finite census gives the bound. Thus the degree series counting failures in this class is the zero polynomial. The test pools contributions from all primes without factoring a discriminant or choosing a local splitting field. [Local splitting criterion](a-degree-cutoff-from-conjugates-of-small-local-degree.md) · [Gram inequality](what-is-finite-in-the-determinant-gap.md)

## An inequality in integers

Let $D$ be the absolute discriminant of $P$. For every $b\ge1$ and $t\ge2$ one has

~~~math
 D^t C_b^{t(t-1)}
 \le (dt)^{dt} M(P)^{(dt-1)b t(t+1)} .                         \tag{1}
~~~

To see this, let $P_j$ be the polynomial of the $`j`$th powers of all roots. It stays irreducible of degree $d$ by the torsion-quotient condition. Its measure is $M(P)^j$. Consequently $P_b,P_{2b},\ldots,P_{tb}$ are pairwise coprime. The absolute discriminant of their product has the upper bound in (1) by Hadamard's inequality on the Vandermonde matrix. Each individual discriminant is divisible by $D$, since the quotient of the two Vandermonde products is a symmetric polynomial in the original roots with integer coefficients.

For each prime $p$ use an embedding into an algebraic closure of $\mathbb Q_p$, with $v_p(p)=1$. Multiplicativity of the Gauss norm for polynomials gives

~~~math
 v_p(C_b)=\sum_{i,j}\min(v_p(\beta_i),v_p(\beta_j)).
~~~

Indeed the minimum coefficient valuation of a product is the sum of the minimum valuations of its factors, as follows by normalizing each factor and reducing modulo the maximal ideal. For two different blocks with exponents $bu,bv$, each difference $\alpha_i^{bu}-\alpha_j^{bv}$ has valuation at least this minimum for the pair $i,j$. Both powers differ from one by multiples of $\beta_i$ and $\beta_j$, respectively. The product discriminant includes $t(t-1)$ ordered cross blocks. Combining their contributions with the self discriminants proves (1).

For the stated cutoff take $b=1$ and $t=2m+4$. As $d\le2^{m^2}$, (1) implies

~~~math
 H\ge \frac{(m^2+3m)\ln2-\ln(2m+4)}{(2m+4)(2m+5)}.
~~~

Here the numerator is positive and we used $D\ge1$. This is greater than $\tfrac12\ln(6/5)$ for every $m\ge3$. At $m=3$ the exact comparison is $2^{36}5^{110}>100\cdot6^{110}$. For monotonicity take twice the numerator minus $(2m+4)(2m+5)\ln(6/5)$. Its derivative is $(4m+6)\ln2-2/(m+2)-(8m+18)\ln(6/5)>0$ because $\ln2>3\ln(6/5)$ and $\ln(6/5)>1/6$. For $m=2$ the remaining even degrees have $M(P)>7/6$ by the census, and $(7/6)^2>6/5$. Now apply $R_k\ge M(P)^2$. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872)

For an exact sample, $P=(X-1)^8+16X^4$ is irreducible and its only cyclotomic root quotient is one. At two every root has $v_2(\alpha_i-1)=1/2$ by the defining equation, so $v_2(C_1)=32$. At every odd prime the product of the $\beta_i$ is a unit since $P(1)=16$. Thus $C_1=2^{32}$, above the threshold $2^{16}$. These checks use the integer resultant directly.

~~~gp
P=(x-1)^8+16*x^4;
R=polresultant(subst(P,x,y),subst(P,x,x*y),y);
if(!polisirreducible(P),error("irreducibility"));
F=factor(R)[,1]; for(i=1,#F,if(F[i]!=x-1 && poliscyclo(F[i]),error("torsion quotient")));
f=subst(P,x,x+1); Z=polresultant(subst(f,x,y),sum(i=0,8,polcoef(f,i)*y^i*x^(8-i)),y);
if(content(Z)!=2^32,error("content"));
~~~

The self discriminants in (1) give a further fixed margin. If $\ln(d/D^{1/d})\le A$ and $\ln C_b\ge c d$ for some fixed $b,c>0$, take any integer $t\ge2$ with $(t-1)c>A+\ln t$. Then

~~~math
 H\ge\frac{(t-1)c-A-\ln t}{b t(t+1)}>0.
~~~

This criterion includes data pooled over many different local extensions.

## What the generating-function asymptotic actually gives

For each fixed admissible $P$ one has

~~~math
 \lim_{b\to\infty}\frac{\ln C_b}{b}=2H,\qquad
 \lim_{r\uparrow1}(1-r)^2\sum_{b\ge1}(\ln C_b)r^b=2H.             \tag{2}
~~~

Indeed the diagonal pairs in the valuation formula contribute exactly $\ln |\mathop{\rm Res}(P,X^b-1)|$. The inverse pairs give the same contribution because the roots are units. These pairs are distinct. Every other pair consists of multiplicatively independent units: two conjugates have the same positive absolute logarithmic height, so a multiplicative dependence forces an equality of powers with exponents of equal absolute value. Reciprocity and the torsion-quotient condition then give equality or inversion.

For each independent pair the Corvaja–Zannier gcd estimate gives $o_P(b)$ for the sum, over finite places of the splitting field, of the smaller of the two valuations times the normalized logarithmic weight. To pass from rational primes to these places, average above $p$ with weights equal to the local degrees divided by the field degree. The summed contribution of all independent pairs is invariant under Galois conjugation. There are finitely many pairs at fixed $P$. Finally $b^{-1}\ln |\mathop{\rm Res}(P,X^b-1)|\to H$ by Gelfond's estimate for nontorsion algebraic roots on the circle. This proves the first limit. The second follows by comparison with $\sum b r^b=r/(1-r)^2$, controlling the tail error by $\epsilon\sum b r^b$ for each $\epsilon>0$. [Corvaja and Zannier, Proposition 2](https://arxiv.org/pdf/math/0311030#page=7) · [Gelfond's estimate in the cyclic resultant formula](https://arxiv.org/pdf/1611.04664#page=4)

The limit (2) depends on the input polynomial. In particular, at fixed $P$ the quantity $\ln C_b/(bd)$ tends to $2H/d$. Positivity of this limit for each input supplies no lower bound uniform in $d$. At $b=1$ the integer gcd may already equal one, as it does for the degree-ten Lehmer polynomial since $|P(1)|=1$. Finding an estimate that covers the remaining degrees at a fixed positive margin is open.
