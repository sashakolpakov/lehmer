# Translated products of common differences at the full width

## A bound for each nonzero value

Use the [selected dyadic decreases (1) and (4)](higher-moments-of-the-product-multiplicity-at-a-decrease.md#which-widths-are-used). Under failure of uniform exponential growth they occur at infinitely many widths $n=2^j$. All statements below hold for every minimizing pair at the selected widths. The prime $p$ has bit length $n$, $x$ has order at least $n$, and we write

~~~math
 B=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln |B|,\qquad
 Q=2S-\ln|B+x^n B|,\qquad s=S/n,\qquad L=\ln(1/s),\qquad
 \eta=\frac{\ln(2+L)}L.
~~~

For an integer $h\ge1$ use repeated addition in

~~~math
           D_h=h(B-B)\cap x^n h(B-B).
~~~

Fix $A>0$ and allow $1\le h\le s^{-A}$. We have $`\ln |D_1|=Q+o(Q)`$ and $`\ln|D_h|\ll_A Q`$.

**Theorem.** For every fixed integer $t\ge1$ there is a $`c_t>0`$. If $`1\le b\le s^{-c_t}`$ and the $b$ translations $`u_i`$ take at most $t$ distinct values, then uniformly in the translations and in $w\ne0$,

~~~math
 \boxed{\displaystyle
 \#\left\{y\in D_h^b:\prod_{i=1}^b(y_i-u_i)=w\right\}
                      \le\exp\big(O_{A,t}(b\eta Q)\big).}           \tag{1}
~~~

The translations and target can even be in $`\overline{\mathbb F}_p`$. With all translations zero one can take $b\le s^{-1/3}$.

For fixed $b$ there is a more general bound. Take $b$ affine forms in $r$ variables over $`\overline{\mathbb F}_p`$ whose linear coefficient matrix has rank $r$. Then

~~~math
 \boxed{\displaystyle
       \#\{y\in D_h^r:\ \ell_1(y)\cdots\ell_b(y)=w\}
                       \le\exp\big(O_{A,b}(\eta Q)\big)
                    \qquad(w\ne0).}                                  \tag{2}
~~~

The earlier [factorization estimate](../2026-12-19/factoring-a-nonzero-product-of-common-returns.md#a-statement-in-the-prime-field) used the shorter prefix at a crossing where the overlap has half the log size of the prefix set. Here we work with the two full adjacent blocks even when $Q=o(S)$. The two descriptions of a common difference give small absolute values at **all** embeddings after a single shift. For the generators of each possible ideal we use the slow growth under repeated addition of the common differences themselves.

### Consequences for arbitrary subsets and additive fibers

On any list of distinct tuples avoiding the zero factors, the product in (1) takes at least the size of the list times $`\exp(-O_{A,t}(b\eta Q))`$ different values. The same assertion holds for (2) with the corresponding loss. In particular this applies to dependent tuples. For a subgroup $`G\le\mathbb F_p^\times`$ and $`u,v\in\mathbb F_p`$, $v\ne0$, one has

~~~math
      \ln\max(1,|D_h\cap(u+vG)|)
                 \le 2s^{c_1}\ln |G|+O_A(\eta Q).                   \tag{3}
~~~

Indeed take $`b=\lfloor s^{-c_1}\rfloor`$ independent elements of the intersection and subtract $u$. Their product lies in $v^b G$.

Take the first coordinates $W$ of **any** fiber of $a+x^n b'$ on $B^2$. Then $`W-W\subseteq D_1`$ and the largest fibers have $`\ln|W|=Q+o(Q)`$. By translation (2) holds on $W^r$. In particular, for every quadratic polynomial in two variables with nonsingular quadratic part, every level other than the value at its critical point contains at most $\exp(O(\eta Q))$ pairs in $W^2$. Indeed translation by the critical point removes the linear terms, and the remaining binary quadratic form factors into two independent linear forms over the algebraic closure since $p$ is odd. Thus if $`|U|\ge\exp(\delta Q)`$ for fixed $\delta>0$ and $U\subseteq W$, the polynomial on $U^2$ takes $`\exp(2\ln|U|+o(Q))`$ values. At most $`2|U|`$ pairs are on the two exceptional lines.

## The small lifts and their sums

Write $K=\mathbb Q(\alpha)$ for the selected field, $d=[K:\mathbb Q]$ and $O=\mathbb Z[\alpha]$, reducing by $\alpha\mapsto x$. From [the selection and degree bounds](higher-moments-of-the-product-multiplicity-at-a-decrease.md#which-widths-are-used), with $H=\ln M(\alpha)$,

~~~math
   s\to0,\qquad H\le s,\qquad L=O(\ln j),\qquad
   \frac{n(\ln j)^3}{j^4}\ll Q\ll\frac n j,\qquad
                      d\ll Qs^{1/3}/L .                              \tag{4}
~~~

The [digit estimate (25)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) and reduction give

~~~math
             \ln |kB|\le S+o(Q)+O((Q/L)\ln(k+1))\qquad(k\ge1).
~~~

Indeed the excess $X$ and gcd degree $f$ there are $O(Q)$ and $O(Q/L)$ respectively by the same selection. For each value in $B+x^n B$ choose one pair giving it. For each $`v\in D_k`$ add $v$ to the first entry and subtract it from the second entry, here taking the second entry already in $x^n B$. The sum recovers the selected pair and hence $v$. Since $-B$ is a translate of $B$, the two outputs have at most $`|(2k+1)B|^2`$ possibilities. Therefore

~~~math
          \ln |D_k|\le Q+o(Q)+O((Q/L)\ln(2k+2)).
~~~

A largest addition fiber has at least $e^Q$ pairs by averaging and distinct first entries, proving the remaining size claims.

Scale by $x^{-n}$ and call the resulting set $`Y=x^{-n}D_h`$. Scaling is absorbed into the forms or translations and target. Each element has a signed reading with digits of magnitude at most $h$ on $[0,n-1]$ and another on $[-n,-1]$. Both lift to the same element of $O$ since $\alpha$ is a unit. In detail, multiply their difference by $\alpha^n$. If nonzero its log absolute norm is at most $2nH+d\ln(2nh)=o(n)$ by (4), which excludes divisibility by $p$. This also gives uniqueness within either window. Denote the set of lifts by $\widetilde Y$. At each embedding use the nonnegative window for $`|\sigma\alpha|\le1`$ and the negative window otherwise. Thus

~~~math
   |\sigma y|\le nh\quad(y\in\widetilde Y),\qquad
   \ln |k\widetilde Y|\ll_A Q\quad(1\le k\le L).                      \tag{5}
~~~

Indeed reduction is injective on these sums by the bound $d\ln(2knh)=o(n)$ for differences, and $`kY\subseteq x^{-n}D_{kh}`$.

## Lifting the same product equation on all its solutions

We give details to allow arbitrary centers in (1) and arbitrary coefficients in (2). We only need a common nonzero value after lifting. That value and the coefficients need not reduce to the specified ones.

Here is an elementary elimination fact. Fix the number $m$ of variables and take an integer $`B_0\ge2`$. Consider any finite list of polynomial equations and one polynomial inequation $g\ne0$ with coefficients in $O$. Suppose degrees are at most $`B_0`$ and all conjugate absolute values of coefficients are at most $`n^{B_0}`$. If the system has a solution after reduction in $`\overline{\mathbb F}_p`$ and

~~~math
                   d B_0^{C_m}\ln n<\ln p,
~~~

then it has a solution over an extension $F/K$ of degree at most $`B_0^{C_m}`$. The coordinates can be written with a common nonzero denominator and numerators in the ring of integers of $F$, all these numbers bounded in every embedding by $`n^{B_0^{C_m}}`$. Here $`C_m`$ depends only on $m$, regardless of the number of equations.

We prove this by induction. With no variables the norm bound lifts every zero and a nonzero reduction guarantees a nonzero element. In the induction step use the last variable $T$. At the given reduced solution for the earlier variables, if every equation vanishes identically in $T$, impose the vanishing of all its coefficients and keep one nonzero coefficient of $g$ nonzero. After induction, choose $T$ among $`0,\ldots,B_0`$ avoiding the zeros of $g$.

Otherwise choose an equation $f$ specializing to degree $e\ge1$ in $T$ and require its higher coefficients to vanish and its coefficient of $T^e$ to stay nonzero. In the quotient by this specialized polynomial, form columns of length $e$ from the remainders of $`T^a f_i`$ for every equation $`f_i`$ and $`0\le a<e`$. They span the ideal of the equations. Adjoin the column of $`g^{B_0}`$. Over an algebraically closed field there is a common root with $g\ne0$ exactly when this last column raises the rank. Indeed if $g$ vanishes at all common roots, their polynomial gcd divides $`g^{B_0}`$ including multiplicities, and the converse follows by evaluation.

If the original rank is $u$, impose zero on every original minor of size $u+1$ and retain a nonzero augmented minor of size $u+1$. Combine its nonvanishing with that of the leading coefficient by multiplication. For polynomial conditions truncate $f$ at degree $e$ and clear powers of its leading coefficient in the remainders. The new degrees and logarithms of the conjugate coefficient bounds divided by $\ln n$ are at most $`B_0^{O_m(1)}`$. Indeed each input has at most $`(B_0+1)^m`$ monomials, the largest power of $T$ to be reduced is at most $`2B_0^2`$, and each reduction step multiplies by a leading coefficient and subtracts a polynomial multiple of the truncated $f$. The log of the coefficient one-norm thus increases by $`O_m(B_0\ln n)`$ per step. Each minor has size at most $`B_0+1`$.

Induction now lifts the earlier variables, preserving the rank increase. Choose a common root of the required type for $T$, increasing the field degree by at most $e$. Upon substitution and clearing the earlier denominator to power $`B_0`$, the univariate equation has integral coefficients of conjugate sizes at most $`n^{B_0^{O_m(1)}}`$. Its leading coefficient $a$ times the chosen root is integral and has conjugate sizes at most $`|\sigma a|`$ plus the largest remaining coefficient size at that embedding, by the root bound. Multiplying the earlier denominator by $a$ gives the asserted common denominator. Increasing $`C_m`$ to absorb the induction bounds proves the fact.

For (1) apply this to the variables for the at most $t$ distinct translations, now in the scaled coordinates. For each solution tuple in the prime field form the polynomial product using the lifted entries of $\widetilde Y$ and variable translations. Require every such product to equal the one for a fixed solution, and that product to be nonzero. If there is no solution the claim is immediate. For (2) use all coefficients of the affine forms as variables and also require one full rank minor to be nonzero, multiplying that minor into the inequation. In this latter case the number of variables depends only on $b$. By (5) one may take $`B_0=O_A(b+1)`$ for large $n$. After lifting and clearing a common denominator in every factor we have one nonzero integral product $`w_0`$ shared by every original solution. The forms now have integral coefficients over $F$. In (1) the coefficient of each corresponding input is the same nonzero denominator. In (2) the rank remains $r$.

For precision, putting $D=[F:K]$, the elimination bounds imply

~~~math
 D\le (C_A(b+1))^{C_t'},\qquad
             \ln|N_{F/\mathbb Q}(w_0)|
                  \le d (C_A(b+1))^{C_t'}\ln n                       \tag{6}
~~~

in (1), with the same type of bounds depending only on $A,b$ in (2). These follow by bounding the product at every embedding by (5) and the lifted coefficient bounds. Choose $`c_t>0`$ sufficiently small that the power on the right, also covering the exponent in the elimination hypothesis, is at most $s^{-1/12}$ for all sufficiently large $n$. This works for each fixed $A$, since the exponent depends only on $t$. Then the required norm comparison follows from $d\ln n\ll ns^{1/3}/L$.

With zero translations no elimination is necessary. For $b\le s^{-1/3}$ every coincidence lifts since the log absolute norm of a nonzero difference is at most $`d\ln(2(nh)^b)=O_A(n/L)=o(n)`$. Use $F=K$ and $`\ln |N_{K/\mathbb Q}(w_0)|\le bd\ln(nh)`$ in this case.

## Divisors and unit equations

Let $`\mathfrak J=(w_0)`$ in the maximal order of $F$. Each factor generates an ideal dividing $\mathfrak J$. If $\tau$ counts ideal divisors, then

~~~math
    \ln\tau_F(\mathfrak J)\le
         D\ln\tau_K(N_{F/K}\mathfrak J)\ll_{A,t} Q/L                 \tag{7}
~~~

with the constant depending on $A,b$ for (2). The first inequality holds prime by prime since at most $D$ primes lie over one prime of $K$ and the exponent in the relative norm dominates each exponent upstairs. Apply the [worst-case estimate (7)](higher-moments-of-the-product-multiplicity-at-a-decrease.md#a-bound-for-the-ideal-sum) to that norm. This costs $`O(Dn^{0.95}+D\ln|N_{F/\mathbb Q}(w_0)|/\ln n)`$. By (4) and (6) the first term is $o(Q/L)$ and the second is $O(ds^{-1/6})$ for the lifted forms. For zero translations the second term is $`O_A(bd)=O_A(Q/L)`$.

Fix one factor and one ideal. Write $V$ for the possible distinct nonzero values of this factor generating that ideal and assume $V$ is nonempty. The quotient of any two lies in the unit group of $F$. Take

~~~math
            k=\left\lfloor\frac{L}{100\ln(2+L)}\right\rfloor ,
~~~

eventually at least two. In (1) the factor is affine in one coordinate, so $`\ln|kV|\ll_A Q`$ by (5). In (2) it is affine in at most $b$ coordinates, giving $`\ln|kV|\ll_{A,b} Q`$.

At one complex embedding choose at least $`|V|/4`$ entries in one sector of angle $\pi/2$. No nonempty sum of these entries is zero. For each fixed $k$-fold sum, divide the entries by one reference element of $V$ and normalize the equation by its nonzero right side. These are nondegenerate solutions of a linear equation in the $k$-fold product of the unit group, of rank at most $kDd$. By [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2),

~~~math
             (|V|/4)^k\le |kV|\exp((6k)^{3k}(kDd+1)).
~~~

The exponential on the right has logarithm $o(Q)$ by (4), $D\le s^{-1/12}$ and $(6k)^{3k}\le e^{L/10}$ eventually. It follows that $`\ln\max(1,|V|)\ll_{A,t}\eta Q`$ in (1), and likewise with $A,b$ in (2). Together with (7) this bounds the number of possible values of each factor. The full list of factors determines the lifted inputs by the rank condition. This proves (1) and (2).

For example, (2) even extends to $`b\le s^{-c_t}`$ if there are at most $t$ distinct coefficients across the entire list of forms, counting constants, and at most a fixed number $a$ of input variables occur in any one form. The bound becomes $`\exp(O_{A,t,a}(b\eta Q))`$. Indeed absorb the common scaling by replacing every form $\ell(y)$ with $x^{-n}\ell(x^n y)$, absorbing a nonzero factor into the target. There are at most $2t$ distinct coefficients after scaling. Keep zero coefficients fixed, use one variable per distinct nonzero coefficient value and keep the rank minor nonzero as above. The degrees of the product and rank minor are at most $b$, and their coefficient one-norms in each embedding are bounded by $(1+a n h)^b$ and $b!$ respectively. Thus $`B_0=O_{A,a}(b+1)`$ suffices, the same elimination applies on decreasing $`c_t`$ if necessary, and $`\ln|kV|\ll_{A,a}Q`$ by (5) on the at most $a$ coordinates of the factor.

The conclusions rule out even a single nonzero product with multiplicity $\exp(\delta Q)$ for fixed arity and fixed $\delta>0$. They do not yet show that the common differences force such a product.
