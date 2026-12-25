# Linear independence over the multipliers retaining a full deficit

Use the [conditioned lists, centers and return frequencies](all-prime-field-projections-of-the-lists-in-a-return.md#a-count-with-coefficients-chosen-after-sampling) at a minimizing pair on the retained bands under failure of uniform exponential growth. Write $n$ for the bit length of the prime $p$, $x$ for the multiplier, $S$ for the natural logarithm of the binary sum count on its first $n$ powers, and $s=S/n\to0$.

A list $J$ at parameter $t\in(0,1)$ consists of two independent lists of $r$ uniform positions conditioned on equal sums of powers, with $2r/S\to t$. Its center $A$ has size $(t+o(1))n$. Put

~~~math
             U_A=\sum_{i\in J}\{-x^i,0,x^i\}\subseteq\mathbb F_p .
~~~

The notation includes the choice of the realized list. Use the same list for all copies of $`U_A`$. For a second such experiment $B$, possibly identical, write

~~~math
    d_{AB}(\lambda)=\ln|U_B+\lambda U_A|-\ln|U_B|,
         \qquad d_B=d_{BB} .
~~~

By [the projection formula (1)–(2)](all-prime-field-projections-of-the-lists-in-a-return.md#a-count-with-coefficients-chosen-after-sampling), for fresh conditionally independent frequencies at these centers,

~~~math
 \ln p-\mathsf H_{A,B}(b_A+\lambda b_B)
                       =s|A|-d_{AB}(\lambda)+o(S) .                  \tag{1}
~~~

This includes $\lambda=0$. We prove that a sum of a bounded number of moving powers, even with coefficients of cost $`d_B=o(S)`$, can have $`d_{AB}=o(S)`$ only by a specific cancellation rule. After grouping shifts that act alike on $B$, every surviving shift has to send almost all of $A$ into $B$. In particular shifts acting differently on $B$ are linearly independent over the [field of multipliers of vanishing normalized cost](#the-field-and-the-cancellation-rule).

## Simultaneous ranks for all column shifts

Take any fixed number of experiments coupled as in the projection formula. For a fixed rational function matrix $`L_0(T)`$ over $\mathbb Q$ with columns $`l_j(T)`$ and arbitrary integer shifts $`|h_j|\le Cn`$, put $`L=L_0(x)\mathop{\mathrm{diag}}(x^{h_j})`$. With probability tending to one, **simultaneously** over the shifts,

~~~math
    \boxed{\displaystyle
        \ln\left|L\left(\prod_j U_{A_j}\right)\right|
          =s\dim_{\mathbb Q}\mathop{\mathrm{span}}
              \{T^{i+h_j}l_j(T):i\in A_j\}+o(S).}                   \tag{2}
~~~

Here $C$ is fixed. In particular for a constant matrix the dimension is a sum over integer sites of the ranks of the columns present there. Identically coupled lists are allowed. The product uses separate choices from the same set for repeated copies.

To prove this, take $`D_0`$ whose rows form a rational function basis of the right kernel of $`L_0`$, transposed. Use $`D=D_0(x)\mathop{\mathrm{diag}}(x^{-h_j})`$ in the projection formula. The kernel projection there has the same image size on the product as $L$, since both maps have kernel the row space of $D$, identified with its transpose. Fixed ranks persist at $x$ by the [fixed-function argument](the-entropy-of-linear-images-of-return-frequencies.md#counting-simultaneous-phase-constraints).

The [information formula (1)](the-entropy-of-linear-images-of-return-frequencies.md#a-rank-formula-at-the-prime) gives the required conditional entropy simultaneously as follows. First choose the centers on the event where the conditional input entropy equals $`m\ln p-s\sum_j |A_j|+o(S)`$ for $m$ inputs, and the conditional chance of their phase constraints (3) there is $1-o(1)$. This event has probability tending to one by the individual information estimates in mean and Markov's inequality. Its definition uses no shifts. At each such tuple the [fiber and output bounds (6) and (8)](the-entropy-of-linear-images-of-return-frequencies.md#counting-each-fiber) hold with errors uniform over all shifts. Apply the two entropy bounds, revealing success or failure, using the full spaces on failure. The correction is $o(S)$ since only $O(S)$ is saved on success. Take the block length in (8) to infinity after the sequence limit. This gives the conditional deficit $sR+o(S)$ simultaneously, where $R$ is the dimension of the kernel of $`L_0`$ on the rational span of the coordinate columns $`T^{i+h_j}e_j`$. Subtracting it from $`s\sum_j |A_j|`$ by the projection formula gives (2).

In particular

~~~math
   d_{AB}(x^h)=s|(A+h)\setminus B|+o(S),\qquad
   d_B(x^h)=\tfrac s2 |(B+h)\triangle B|+o(S).                        \tag{3}
~~~

All subsequent finite estimates hold with probability tending to one, uniformly over the shifts in the stated ranges and over all indicated prime-field coefficients, even chosen after the lists. We take finitely many applications of (2) and the [bounded sumset estimates (6)–(7)](all-prime-field-projections-of-the-lists-in-a-return.md#counting-both-sides-of-a-fiber) on one such event. In particular for $W$ a sum of boundedly many dilates of $`U_B`$, $`\ln|qW|=\ln|W|+o(S)`$ for every fixed positive integer $q$, using iterated sumsets. Indeed $W$ is a linear image of a product of copies of $`U_B`$.

## A lower bound from separating translates

Fix $k\ge1$, $`C>0`$ and put $M=\lceil(C+1)n\rceil$. For $`|h_j|\le Cn`$ and nonzero $`\lambda_j\in\mathbb F_p`$ let

~~~math
       \lambda=\sum_{j=1}^k\lambda_j x^{h_j},\qquad
       B_0=\begin{cases}B&\lambda\ne0,\\ \varnothing&\lambda=0.\end{cases}
~~~

For every pivot $\ell$ we claim

~~~math
 \boxed{\begin{aligned}
   s|(A+h_\ell)\setminus B_0|
       \prod_{j\ne\ell}\frac{|(B+h_j)\triangle(B+h_\ell)|}{2(2M+1)}
       \ &\le\ d_{AB}(\lambda/\lambda_\ell)
                     + k\sum_{j\ne\ell}d_B(\lambda_j/\lambda_\ell)
                     +o(S),
   \\ d_{AB}(\lambda)
       \ &\le\ \sum_j\big(s|(A+h_j)\setminus B|+d_B(\lambda_j)\big)
                     +o(S).
 \end{aligned}}                                                       \tag{4}
~~~

The empty product is one. For nonzero $a$ and arbitrary $b$, the triangle bound is

~~~math
                 d_{AB}(ab)\le d_B(a)+d_{AB}(b).
~~~

Indeed $`|U_B+abU_A|\,|aU_B|\le|U_B+aU_B|\,|aU_B+abU_A|`$ by inserting opposite elements of $`aU_B`$ into one representation per output. We also have $`d_B(a^{-1})=d_B(a)`$. Further, $`bU_A`$ is covered by at most $`\exp(d_{AB}(b))`$ translates of $`2U_B`$. Take a maximal disjoint family of translates of $`U_B`$ with centers in $`bU_A`$ and use symmetry. This covering, (3), the triangle bound and bounded sumset growth prove the upper bound in (4).

For the lower bound take arbitrary $`v_j\in[-M,M]\cap\mathbb Z`$ for $j\ne\ell$. Form

~~~math
       E=B_0\cup\bigcup_{j\ne\ell}(B+v_j),\qquad
       W=W_0+\sum_{j\ne\ell} x^{v_j}U_B,
       \quad W_0=\begin{cases}U_B&\lambda\ne0,\\ \{0\}&\lambda=0.\end{cases}
~~~

For a subset $J$ of the indices count the tuples

~~~math
      \Phi_J=\{(x^{h_j}u+w_j)_{j\in J}: u\in U_A,\ w_j\in W\}.
~~~

Multiply row $j$ by $`x^{-h_j}`$. The common input column now consists of ones, and each copy used to form a $`w_j`$ has a single shift times a coordinate column. By (2),

~~~math
  \ln|\Phi_J|
     = |J|\ln|W|
       + s\left|\{i\in A:\exists j\in J,\ i+h_j\notin E\}\right|
       +o(S).
~~~

Indeed the coordinate columns give $`|J||E|`$ dimensions and the common column adds one wherever at least one of the corresponding coordinates is missing. Also $`\ln|W|=s|E|+o(S)`$.

Given all outputs other than the pivot, its possible values lie in a translate of

~~~math
                 W+(\lambda/\lambda_\ell)U_A
                           +\sum_{j\ne\ell}(\lambda_j/\lambda_\ell)W .
~~~

The middle set is zero if $\lambda=0$ and otherwise is covered by $`\exp(d_{AB}(\lambda/\lambda_\ell))`$ translates of $`2U_B\subseteq 2W`$. Each remaining scaled $W$ is covered by at most $`\exp(k d_B(\lambda_j/\lambda_\ell))`$ translates of $2W$, by covering each constituent separately. Thus the log number of possibilities is at most $`\ln|W|`$ plus the right side of the lower bound in (4). On subtracting the two counts for $\Phi$ we conclude that this right side bounds

~~~math
          s|\{i\in A: i+h_\ell\notin E,\quad
                               i+h_j\in E\ \text{for all }j\ne\ell\}|.
~~~

Take the $`v_j`$ independently uniform. For $`i+h_\ell\notin B_0`$, require each $`B+v_j`$ to cover $`i+h_j`$ and miss $`i+h_\ell`$. Every shift covering $`i+h_j`$ lies in the allowed range. The probability is precisely the product in (4). Averaging proves the claim.

## The field and the cancellation rule

For the limit statement take any sequence of realizations on which the preceding estimates hold for all fixed integer bounds on $C,k$ and all fixed sumset orders. Such events have probability tending to one by increasing the bounds sufficiently slowly. Fix a nonprincipal ultrafilter on the sequence. In the field of sequences of prime-field elements modulo equality along the ultrafilter put

~~~math
     F_B=\{a:\lim d_B(a)/S=0\},\qquad
     H_B=\{h=O(n):\lim |(B+h)\triangle B|/n=0\},
~~~

using ultralimits and identifying integer sequences in the same way. The first set is a subfield. Inversion and multiplication follow from the triangle bounds, and addition from the covering by translates of $`2U_B`$ and bounded sumset growth. It contains one and hence the rationals since $p\to\infty$. The second set is a subgroup under addition, and (3) gives $`h\in H_B`$ exactly when $`x^h\in F_B`$.

**Linear independence.** Powers $`x^{h_j}`$ for distinct cosets of $`H_B`$ in the group of $O(n)$ shifts are linearly independent over $`F_B`$. Indeed a nontrivial relation with zero coefficients omitted would give $\lambda=0$ in (4). Dividing by $S$, the right side tends to zero while the left has positive limit since $`|A|/n`$ has positive limit and every factor does as well.

Consequently the degree of $x^h$ over $`F_B`$ equals the additive order of $h$ modulo $`H_B`$, with infinite order giving transcendence. Indeed the first powers up to that order are independent, and at finite order $q$ we have $`x^{qh}\in F_B`$. Also every $`h\in H_B`$ satisfies $`|h|/n\to0`$ along the ultrafilter, since otherwise a fixed multiple would move $B$ disjointly from itself. Thus for rationally independent real numbers $`\rho_j`$ the elements $`x^{\lfloor \rho_j n\rfloor}`$ are algebraically independent over $`F_B`$, as distinct monomials have shifts differing by a nonzero limiting multiple of $n$.

**Inclusion.** In any sum $`\lambda=\sum_j\lambda_j x^{h_j}`$ with coefficients in $`F_B`$, choose one representative $h$ per coset, replace each $`x^{h_j}`$ there by $`x^{h_j-h}x^h`$, combine the coefficients and drop zeros. Then

~~~math
     \lim d_{AB}(\lambda)/S=0
             \quad\Longleftrightarrow\quad
     \lim |(A+h)\setminus B|/n=0
                       \quad\text{for every surviving }h .            \tag{5}
~~~

This follows from (4) and the triangle bound, now that distinct representatives have positive separation. The condition is independent of the representative by the definition of $`H_B`$. For a finite family of coefficients and shifts one can equivalently take subsequences on which the normalized costs and symmetric differences converge and all zero tests stabilize.

In particular, for $A=B$ a quotient of two such sums with nonzero denominator retains the full deficit in (1) exactly when their coefficient vectors after grouping by coset are proportional over $`F_B`$, using zero for missing coefficients. Indeed subtract the quotient times the denominator from the numerator and use independence. This applies to moving Laurent polynomials of bounded support with fixed rational coefficients, including exact cancellation of some classes in the prime field. The restrictions alone do not supply a violating relation.
