# A cubic predictor for binary sums with missing positions

## A fourth-order remainder

Let $\beta$ be a nontorsion algebraic unit of log Mahler measure $H$, with $a=1-e^{-2H}\le10^{-6}$. Let $P$ project in real $`\ell^2(\mathbb N_0)`$ onto the span of the real and imaginary parts of $`(z^j)_{j\ge0}`$ over the contracting conjugates $z$ of $\beta$. Put $`p_i=P_{0i}`$ and $`u_i=p_i/a`$. For a finite set $A$ of positions, let $B(A)$ denote the Shannon entropy in nats of the sum of $\beta^i$ over a uniform subset of $A$. We may equally use any reduction preserving the binary equalities on $A$.

**Theorem.** We have

~~~math
 \boxed{\displaystyle
 B(A)\ \ge\ (H-10^7 a^4)|A|
           +\frac18\sum_{i\in A}\sum_{\substack{j\ge1\\ i+j\notin A}}p_j^2 .}
                                                                         \tag{1}
~~~

Thus the cost of a missing shift is measured by the same coefficients as in the [reverse prediction bound](predicting-the-positions-of-a-small-binary-sumset-in-reverse-order.md#coefficients-for-the-prime-cycle). In particular if $`B(A)\le (H+O(H^4))|A|`$, then

~~~math
            \sum_{j\ge1}\frac{u_j^2}{W}\,|A\triangle(A+j)|
                \ll H^3 |A|,\qquad W=(1-a)/a .                       \tag{2}
~~~

Indeed $`\sum_{j\ge1}p_j^2=a(1-a)`$ and twice the number of $i\in A$ with $i+j\notin A$ is the indicated symmetric difference.

The information about a sign is bounded below using a polynomial in the entire vector of observations. The term of degree three cancels the cubic error in $H$. The required identity for its squared norm comes from telescoping fourth powers of projection entries.

## The projection and the cancellation

Write $E$ for the range of $P$. The left shift on $E$ is invertible and has determinant of absolute value $e^{-H}$. Indeed the eigenvalues on the complexification are the distinct contracting roots, whose product in modulus is $e^{-H}$ by the unit property. The shift removes just the first coordinate from the squared norm, so its squared singular values have product $`1-\|Pe_0\|^2`$. This proves $`P_{00}=\|p\|^2=a`$. Every coordinate functional on $E$ has norm at most $\sqrt a$ by contraction under the left shift. Hence $`P_{ii}\le a`$ and $`|P_{ij}|\le a`$.

The right shift of $E$ equals $`(E+\mathbb R e_0)\cap e_0^\perp`$, since the left shift maps $E$ onto itself. To project onto $`E+\mathbb R e_0`$, add the projection onto $`e_0-p`$ to $P$. Then remove the projection onto $`e_0`$. Reading the entries with both indices positive gives

~~~math
             P_{i-1,j-1}=P_{ij}+\frac{p_i p_j}{1-a}
                           \qquad(i,j\ge1).                          \tag{3}
~~~

Consider the symmetric array and two scalars

~~~math
       C_{rst}=\sum_j p_j P_{jr}P_{js}P_{jt},\qquad
       D=\sum_{r,s,t} C_{rst}^2=\sum_{i,j}p_i p_j P_{ij}^3,\qquad
       Q=\sum_i p_i^4.
~~~

Unspecified indices range from zero to infinity. All entries decay exponentially at the fixed unit since $E$ has a finite basis of exponentially decaying sequences. The equality for $D$ uses $P^2=P$. We have $Q\le a^3$ and

~~~math
       D\le a\sum_{i,j} \tfrac12 (p_i^2+p_j^2)P_{ij}^2
          \le a^3,\qquad
       |D-Q/2|\le24 a^4.                                             \tag{4}
~~~

For the last estimate, telescope (3) in fourth powers. The left side of

~~~math
  2Q-a^4=\sum_{i,j\ge1}(P_{i-1,j-1}^4-P_{ij}^4)
       =\frac4{1-a}(D-2aQ+a^5)+R
~~~

comes from the first row and column. The omitted quadratic, cubic and quartic terms in $`p_i p_j/(1-a)`$ contribute in absolute value at most $24a^4+32a^5+16a^6$, using $`|P_{ij}|\le a`$, $`\sum_i p_i^2=a`$ and $`|p_i|\le a`$. This proves (4).

## A polynomial test for the first sign

Let $`X_0,X_1,\ldots`$ be independent uniform signs. First use all sites. Put $Y=PX$, with the product given by convergent series, and define

~~~math
    L=Y_0,\qquad
    U=\sum_j p_j(Y_j^3-3P_{jj}Y_j),\qquad
    F=(1+a)L+U/3.
~~~

These tests will be used in the inequality $`I(X_0;Y)\ge\mathbb E[X_0 F-\ln\cosh F]`$. This follows by comparing the conditional sign law with the law assigning probability $e^{xF}/(2\cosh F)$ to sign $x$. We compute the right side to fourth-order error.

Expansion using $`X_i^2=1`$ gives

~~~math
     U=\sum_{r,s,t\ \mathrm{distinct}} C_{rst} X_r X_s X_t
                           -2\sum_i C_{iii}X_i ,
~~~

where the sum uses ordered triples. With any two indices fixed the array is in $E$ in its third index, so $`\sum_{r,t} C_{rrt}^2\le aD`$. The sum of squares over all triples with repeated indices is at most $3aD$. The same argument applies to $p^{\otimes3}$ with squared norm $a^3$. Orthogonality of sign monomials now gives

~~~math
 \begin{aligned}
   \mathbb E X_0 U&=-2Q,\qquad \mathbb E L U=-2D,
   \\ \mathbb E U^2&=6D+O(22a^4),\qquad
   \mathbb E L^3U=6Q+O(30a^4).
 \end{aligned}                                                       \tag{5}
~~~

In the rest of this proof $O(M)$ with an explicit numerical factor inside means an absolute error at most $M$. For the last identity the complete contraction is $\langle C,p^{\otimes3}\rangle=Q$, and repeated indices cost at most $3a^4$ before multiplying by six. The linear part of $L^3$ has coefficients $`3a p_i-2p_i^3`$. Its contribution is $`-6aD+4\sum_i p_i^3 C_{iii}`$, bounded in magnitude by $10a^4$ using Cauchy–Schwarz, $`\sum_i p_i^6\le a^5`$ and $`\sum_i C_{iii}^2\le aD`$.

The needed higher moments follow from
$\mathbb E L^4=3a^2-2Q$ and $`\mathbb E L^6=15a^3-30aQ+16\sum_i p_i^6`$, by expansion. To control the remainders, a polynomial $V$ of sign degree at most $s$ satisfies

~~~math
                       \|V\|_{2r}\le (2r-1)^{s/2}\|V\|_2
~~~

for positive integer $r$. Indeed $`\mathbb E_X(v+Xw)^{2r}\le(v^2+(2r-1)w^2)^r`$ for one sign by coefficient comparison. Induct on the number of signs, applying the triangle inequality in $L^r$ to the two squares, since the coefficient of the last sign has degree at most $s-1$. Approximation gives the same inequality for limits in $L^2$.

In particular $`\|L\|_8\le3\sqrt a`$, $`\|U\|_8\le60a^{3/2}`$ by (5), $`\|F-L\|_8\le23a^{3/2}`$ and $`\|F\|_8\le4\sqrt a`$. This gives

~~~math
 \begin{aligned}
   \mathbb E X_0 F&=a+a^2-2Q/3,
   \\ \mathbb E F^2/2&=a/2+a^2+a^3/2-D/3+O(4a^4),
   \\ \mathbb E F^4/12&=a^2/4+a^3+Q/2+O(10^4 a^4),
   \\ \mathbb E F^6/45&=a^3/3+O(10^4 a^4).
 \end{aligned}
~~~

For the fourth moment retain $L^4+4L^3(F-L)$ and use (5). The discarded terms have total absolute mean at most $6(4\sqrt a)^2(23a^{3/2})^2$. For the sixth moment replacing $F$ by $L$ costs at most $6(4\sqrt a)^5(23a^{3/2})$.

For real $x$,

~~~math
           \ln\cosh x=x^2/2-x^4/12+x^6/45+O(16|x|^8).
~~~

Indeed the seventh derivative of $\tanh x$ is a polynomial in $\tanh x$ with sum of absolute coefficients at most $`2^7\,7!`$ by repeated differentiation. Thus

~~~math
 \begin{aligned}
       \mathbb E[X_0F-\ln\cosh F]
         &=a/2+a^2/4+a^3/6+(D-Q/2)/3+O(2\cdot10^6 a^4)
         \\ &\ge H-3\cdot10^6 a^4 .
 \end{aligned}                                                       \tag{6}
~~~

Here we used (4) and $H=-\tfrac12\ln(1-a)$.

## Deleting arbitrary sites

Keep any finite set $`J\subseteq\mathbb N_0`$ containing zero. Observe only $`Y_J=P\sum_{i\in J}X_i e_i`$. Let $G$ be the conditional mean of $F$ given the kept signs. Then $G$ is a function of $`Y_J`$, since we can evaluate it by adding independent signs at the missing positions and averaging the test. Also $`\mathbb E X_0G=\mathbb E X_0F`$.

The curvature of $\ln\cosh x$ is at least $1-x^2$. Taylor's inequality about $G$, followed by conditioning, gives

~~~math
 \begin{aligned}
   \mathbb E[\ln\cosh F-\ln\cosh G]
     &\ge\tfrac12\mathbb E[(F-G)^2(1-F^2-G^2)]
     \\ &\ge\tfrac14\mathbb E(F-G)^2 .
 \end{aligned}
~~~

Indeed $`\|F-G\|_4^2\le27\|F-G\|_2^2`$ by the degree bound, and $`\|F\|_4^2+\|G\|_4^2\le32a`$. The linear coefficients at the missing sites alone give

~~~math
    \mathbb E(F-G)^2
       \ge\sum_{i\notin J}\big((1+a)p_i-2C_{iii}/3\big)^2
       \ge\tfrac12\sum_{i\notin J}p_i^2-\tfrac49 aD .
~~~

Combining these estimates with (6) proves

~~~math
       I(X_0;Y_J)\ge H-10^7a^4+\tfrac18\sum_{i\notin J}p_i^2 .
~~~

Finally reveal the signs on $A$ in increasing order, while observing the total binary sum. At site $i$ subtract the known earlier readings and divide by $\beta^i$. The resulting sum determines the projected observation $`Y_J`$ for $`J=\{j\ge0:i+j\in A\}`$, using the change from bits to signs. Indeed equal readings at $\beta$ agree at every contracting conjugate. The same conclusion follows for any reduction preserving the binary equality partition. The information chain rule, as in the [bit prediction proof](predicting-the-positions-of-a-small-binary-sumset-in-reverse-order.md#proof), now sums the displayed lower bound to give (1).
