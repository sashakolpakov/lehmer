# A hypersurface of controlled measure for any list of powers

## A model that preserves the relations

Let $\alpha$ be a nontorsion algebraic unit. Use $m$ for logarithmic Mahler measure on all the variables of a polynomial. For a rational subspace $U\subseteq\mathbb Q^A$ write $h(U)$ for the log covolume of $U\cap\mathbb Z^A$ in its span, with $h(0)=0$. This is the log Euclidean norm of its primitive integral exterior vector.

Take a real bound $t\ge2$, a finite set $A$ of at most $t$ distinct integers and a nonzero rational space $U$ of relations on $`(\alpha^i)_{i\in A}`$. Fix $C\ge1$. Suppose

~~~math
       h(U)\le t^C,\qquad
       i=i_0+x_i\cdot s,\qquad s\in\mathbb Z^k,\quad x_i\in\mathbb Z^k,
        \quad \|x_i\|_\infty\le t^C,\qquad 1\le k\le t .               \tag{1}
~~~

The common translation $`i_0`$ may be arbitrary.

**Theorem.** There are a free abelian group $G$, a surjection $\pi:\mathbb Z^k\to G$, a homomorphism $\ell:G\to\mathbb Z$ with $\ell(\pi x)=s\cdot x$, and a primitive irreducible Laurent polynomial $P$ in the group ring $\mathbb Z[G]$ such that

~~~math
     \boxed{\begin{gathered}
           m(P)\gg_C (k^2\ln(2t))^{-3},
           \\ P\ \bigg|\ \sum_{i\in A}u_i X^{\pi x_i}
                             \qquad (u\in U\cap\mathbb Z^A).
     \end{gathered}}                                                   \tag{2}
~~~

Here $X^g$ denotes the monomial of character $g$, in any lattice basis of $G$. Changing basis preserves Haar measure. The monomials in (2) are distinct by $\ell$. We can require $P$ to vanish at the point $X^g=\alpha^{\ell(g)}$ of the torus.

This gives two bounds used in [the grouping argument](a-nearly-linear-bound-in-the-rank-for-integer-relations-between-powers.md). First,

~~~math
                 h(U)\gg_C \frac{\dim U}{(k^2\ln(2t))^3}.              \tag{3}
~~~

Second, if $D\subseteq G$ is any finite set of distinct characters, every rational space $V\subseteq\mathbb Q^D$ of relations among their monomials in the fraction field of $\mathbb Q[G]/(P)$ satisfies

~~~math
                           h(V)\ge m(P)\dim V .                         \tag{4}
~~~

Indeed in (4) identify an integral row with its Laurent polynomial, an isometry on coefficients. Every such polynomial is divisible by $P$ integrally by Gauss's lemma. Use integer echelon reduction in lexicographic order of the monomials, then orthogonalize in order of increasing leading monomials. Every residual is still a real multiple of $P$ and has leading coefficient a nonzero integer multiple of the leading coefficient of $P$. Hence the quotient has log measure at least zero by successive Jensen inequalities. Parseval and Jensen give log norm at least $m(P)$ for the residual. Summing proves (4) and taking the original monomials gives (3).

Taking $`k=|A|`$ and using the standard basis as $`x_i`$ always works. The resulting lower bound in (2) is only an inverse polynomial in $t$. Its strength is that it continues to hold for the **same** polynomial in (4) on arbitrarily large sumsets of the new labels, independently of the degree and measure of $\alpha$.

## A subtorus with one more dimension

Remove $`i_0`$ by translation. Write $Z$ for $k$ torus coordinates. Every saturated lattice $\Lambda\subseteq\ker(s\cdot)$ gives the subtorus $`T_\Lambda`$ defined by $Z^v=1$ for $v\in\Lambda$. Its character group is the free quotient $\mathbb Z^k/\Lambda$. Indeed a basis of $\Lambda$ extends to an integral basis of the ambient lattice. The point $`\alpha^s=(\alpha^{s_1},\ldots,\alpha^{s_k})`$ lies in this torus. A nonzero row polynomial

~~~math
                           F_u(Z)=\sum_i u_i Z^{x_i}
~~~

does not vanish identically on any such torus since distinct characters remain distinct.

Choose $\Lambda$ of **least rank** $j$ for which $`T_\Lambda`$ has a hypersurface $X$ irreducible over $\mathbb Q$, containing $\alpha^s$, on which all $`F_u`$ for $u\in U$ vanish. This is possible. For $\Lambda=\ker(s\cdot)$ the torus has dimension one, since $s\ne0$, and the point with its conjugates gives a hypersurface over $\mathbb Q$. In particular $j\le k-1$. Now let $G=\mathbb Z^k/\Lambda$, let $\pi$ be the quotient map and let $\ell$ be induced by $s\cdot$. In the Laurent ring of $G$ the hypersurface has one primitive irreducible equation $P$ by unique factorization. This gives the divisibilities in (2).

The equation cannot be cyclotomic in a monomial up to a Laurent unit. Indeed a cyclotomic equation at $\alpha^s$ requires a nonzero character $g$ with $\alpha^{\ell(g)}$ a root of unity. Thus $\ell(g)=0$ and the cyclotomic root is one. Using a primitive character, the equation is then $X^g=1$. But all row monomials are still distinct on this subtorus, since they have distinct images under $\ell$. This is impossible.

We use the projective closure in $\mathbb P^k$ via $`[1:Z_1:\cdots:Z_k]`$. Write $e$ and $h$ for the degree and log measure of the primitive Chow form of the closure of $X$, respectively. Its dimension is $k-j-1$. When $j\ge1$ let $`\lambda_1\le\cdots\le\lambda_j`$ be the successive minima of $\Lambda$ for the maximum norm in the ambient coordinates. Take independent $`v_a\in\Lambda`$ with $`\|v_a\|_\infty=\lambda_a`$. We claim that

~~~math
               e+h\le \exp(O_C(k\ln(2t)))\prod_{a\lt j}\lambda_a .
                                                                         \tag{5}
~~~

The product **omits the last minimum**.

Indeed take the saturation $\Lambda'$ of the span of the first $j-1$ vectors. The torus $`T_{\Lambda'}`$ has dimension two more than $X$. Obtain its closure by successive binomial cuts $`Z^{v_a}=1`$ for $`a<j`$, at each step keeping the closure of the torus for the saturated span so far. This is a component since it has the right dimension, and each new binomial cuts properly by independence.

On $`T_{\Lambda'}`$ cut with any nonzero row, taking an irreducible component over $\mathbb Q$ containing $X$. At least one other row does not vanish identically on this component. Otherwise this component itself, restricted to the torus, would give a hypersurface as in the choice of $\Lambda$ with smaller lattice rank. Cut by such a row. Then $X$ is a component by dimension. We use a basis of integral rows from signed primitive maximal minors, with entries of absolute value at most $\exp(h(U))$.

To see (5) explicitly, clear Laurent monomials and homogenize. Each binomial has degree at most $`k\lambda_a`$ and log coefficient one-norm at most $\ln 2$. The two remaining equations have degrees at most $2kt^C$ and log coefficient one-norm at most $t^C+\ln t$. At each cut of degree $D$ and log coefficient one-norm $b$, use the [component bounds](counting-labels-by-heights-of-generic-sections.md#cutting-a-projective-variety-over-the-rationals) $e'\le De$ and $h'\le Dh+eb$. The starting degree and height for $\mathbb P^k$ are one and at most $\ln((k+1)!)$. Dividing the height recurrence by the running product of degree bounds proves (5).

## Counting cosets in a large box

Assume $j\ge1$. For integers $`R\ge\lambda_j`$ let $`N_R`$ count the distinct cosets modulo $\Lambda$ represented by the integer box $[0,R]^k$. We have

~~~math
              N_R\ge 2^{-j} R^{k-j}\prod_{a\le j}\lambda_a .           \tag{6}
~~~

To prove it split each fiber successively into cosets modulo $2^b\Lambda$ for $b=0,1,\ldots$. Inside any such coset, differences divided by $2^b$ are in $\Lambda$ with maximum norm at most $R/2^b$. Their span has dimension at most the number of minima at most $R/2^b$. Their reductions modulo $2\Lambda$ have dimension at most this as well, by taking minors in a lattice basis. Thus the branching at this step is bounded by two to that dimension. Once $2^b>R$ all cosets contain at most one point of the box. Multiplying gives fiber size at most $`\prod_{a\le j}(2R/\lambda_a)`$, as required.

Conversely, take one monomial per coset, homogenized to degree $kR$. Their restrictions to $X$ satisfy the [generic section estimate (11)](counting-labels-by-heights-of-generic-sections.md#hypersurfaces-in-a-subtorus-over-the-rationals)

~~~math
       N_R m(P)\le (kR+1)^{k-j-1}
          \left(e\,m(P)+kR h+\tfrac e2\ln N_R\right).
~~~

In fact the height of the rational relations is at least $m(P)$ times their dimension by (4), and the upper bound charges the Chow height just once per generic section. Divide by $R^{k-j}$ and let $R$ tend to infinity with all other data fixed. As $`\ln N_R\le k\ln(R+1)`$, (6) gives

~~~math
           2^{-j}m(P)\prod_{a\le j}\lambda_a
                            \le k^{k-j}h .
~~~

The product in (5) cancels every factor except the last. We get

~~~math
                           \lambda_j m(P)
                                \le\exp(O_C(k\ln(2t))).                \tag{7}
~~~

## A degree in just one direction

Write $`\lambda=\lambda_j`$ for $j\ge1$ and $\lambda=1$ for $j=0$. Choose a primitive integral vector $v$ orthogonal to $\Lambda$ separating the words $`x_i`$, with

~~~math
                    \|v\|_\infty\le k(t^2+1)(k\lambda)^k .
~~~

Indeed no difference of the words belongs to the rational span of $\Lambda$, by pairing with $s$. Take an invertible $j$-column minor of the matrix with rows $`v_a`$ and solve the orthogonality equations by Cramer's rule. Clearing its determinant gives a rational basis of the orthogonal complement with integral entries bounded by $(k\lambda)^k$. At $j=0$ use the standard basis. In combinations with coefficients from $`\{0,\ldots,\lfloor t^2\rfloor\}`$ each excluded equality cuts out a proper hyperplane, containing at most a $1/(\lfloor t^2\rfloor+1)$ fraction of the grid. Choose a combination outside their union and divide by its content.

The pairing with $v$ gives a surjection $G\to\mathbb Z$. Take a basis of the kernel followed by an element mapping to one. In the last variable of this basis every nonzero row polynomial has distinct exponents, so its leading coefficient is a single nonzero rational times a Laurent monomial in the other variables. Hence a nonunit Laurent divisor over $\mathbb Q$ has positive degree in that variable after removing monomials. Exponent spans add under multiplication. Thus the degree $D$ of $P$ in this direction satisfies

~~~math
            1\le D\le 2kt^C\|v\|_\infty,\qquad
                  \ln(3D)\ll_C k\ln(2t\lambda).
~~~

The [one-variable measure bound (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) applies with all other variables unrestricted. We excluded its cyclotomic alternative. It follows that

~~~math
                         m(P)\gg_C(k\ln(2t\lambda))^{-3}.              \tag{8}
~~~

If $j\ge1$, combine (7) and (8). With $y=\ln\lambda$ we get $`y\le O_C(k\ln(2t))+3\ln(\ln(2t)+y)`$, hence $`y\ll_C k\ln(2t)`$ by absorbing the logarithmic term. This last estimate is automatic when $j=0$. Substitution in (8) proves (2).

The lower bound applies to the chosen hypersurface. Its equation need not be the minimal polynomial of $\alpha$, so the conclusion for the original unit is the cost of its relations in (3).
