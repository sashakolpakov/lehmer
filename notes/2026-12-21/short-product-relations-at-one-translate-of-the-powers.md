# Short product relations at one translate of the powers

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order $r\ge n$. Put

~~~math
       Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad s=\frac{\ln|Y|}{n}.
~~~

Fix $C\ge1$ and a positive integer $h$. Set $W=\lfloor Cn\rfloor$. For any $`a,b\in\mathbb F_p^\times`$ count the pairs $(e,v)$ satisfying

~~~math
 \begin{gathered}
     \prod_{j=0}^{W}(1+a x^j)^{e_j}=b x^v,\qquad |v|\le W,
       \qquad e_j,v\in\mathbb Z,\quad 1\le\sum_j|e_j|\le h,
     \\ 1+a x^j\ne0\quad(e_j\ne0),\qquad
     a^2x^{i+j}\ne1\quad(i\ne j,\ e_i e_j\ne0).
 \end{gathered}                                                       \tag{1}
~~~

Omit factors of exponent zero. The last restriction removes reciprocal pairs. Indeed if $a^2x^{i+j}=1$, then $(1+a x^i)/(1+a x^j)=a x^i$ when both factors are nonzero.

## A bound for the entire list of relations

**Theorem.** There is an absolute $c>0$ such that at every sufficiently large prime, simultaneously for all the parameters above,

~~~math
 \boxed{\displaystyle
          s\le\frac{c}{C h^2}
            \quad\Longrightarrow\quad
           \#\{(e,v)\text{ in (1)}\}\le B_h ,}                      \tag{2}
~~~

where $`B_h`$ depends only on $h$. One choice is

~~~math
     M=2^{h+1},\qquad U=\exp((6M)^{3M}(M+1)),\qquad
                  B_h=4^h M^M U^M .
~~~

In particular, with $b=1$ we count **all** short multiplicative relations after cancelling common factors. The common value after moving the negative powers to the other side may vary from one relation to the next. The same bound covers the balanced relations $`\sum j e_j=2v`$ when $a=1$. For this translate the reciprocal-pair restriction is automatic under the small-rate hypothesis, since we will have $r>2W$.

For comparison see the [unbalanced Zech relations](../2026-12-13/short-relations-among-the-zech-logarithms-of-a-primitive-root.md), the [bound per target for products of sparse sums](../2026-12-16/how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md), and the [translated product test with a polynomial modulus of degree one less than the number of factors](../2026-12-16/one-exceptional-residue-for-products-of-translated-powers.md). Here one scalar translate suffices at every fixed number of factors. The bound is independent of the order-to-length ratio.

## Distinct products and a test inside one subgroup

Take $h=2l$. Under the small-rate hypothesis of (2), delete the union of the supports of (1) for $b=1$, at most $`2lB_{2l}`$ indices at this $a$. On any remaining set $I$ avoiding zero factors and reciprocal pairs, the products

~~~math
                 x^v\prod_{j\in J}(1+a x^j),\qquad
                  0\le v\le W,\qquad
               J\text{ an }l\text{-multiset from }I                 \tag{3}
~~~

are all different. Two distinct multisets giving a collision would leave a nonempty relation (1) after cancellation, and $r>2W$ distinguishes the powers for a fixed multiset.

For example, when $a=C=1$ we obtain, for each fixed $l$ under the same hypothesis,

~~~math
  \ln\left|\left\{x^v\prod_{i=1}^l(1+x^{j_i}):
                      0\le v,j_i\lt n\right\}\right|
            =(l+1)\ln n-\ln(l!)+o(1).
~~~

Indeed at most $`2lB_{2l}`$ sites are discarded and none of the original factors vanish since $r>2n$. Count multisets with and without those sites. The deletion result also works for growing $h=2l$ with $`h\le\tfrac12\log_2\ln\ln n`$ and $s\le c/(Ch^2)$. In that range $`h B_h=n^{o(1)}`$ since $`\ln\ln B_h=O(h2^h)`$.

For any multiplicative subgroup $G$ containing $x$, let $m$ be the number of positions $0\le j\le W$ at which $1+a x^j$ belongs to one prescribed coset of $G$. Reciprocal pairs among these positions form a matching, since $r>2W$. Discard the exceptional indices and keep at least half the rest, keeping at most one member of each pair. For these indices every product in (3) belongs to one coset of $G$. Consequently

~~~math
    \boxed{\displaystyle
       m> 2l B_{2l}+2\left(\frac{l!\,|G|}{W+1}\right)^{1/l}
           \quad\Longrightarrow\quad
                  \ln|Y|>\frac{cn}{4C l^2}.}                         \tag{4}
~~~

Indeed $`(W+1)\binom{|I|+l-1}{l}\le|G|`$ under the small-rate hypothesis. Multiplying by a constant converts the test to any nonzero additive translate of the powers. In particular, take $G=\langle x\rangle$ and $C=1$. For fixed $A\ge1$ and $\delta>0$, at every order $n\le r\le n^A$, at least $n^\delta$ such hits imply $`\ln|Y|\gg_{A,\delta} n`$, by taking $l>(A-1)/\delta$. No primes have been removed.

## One algebraic translate for all the equations

Suppose $s\le c/(C h^2)$ for a sufficiently small absolute constant $c$. The [all-input lift and degree bound (5)](a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) give a nontorsion unit $\beta$ reducing to $x$ with

~~~math
       K=\mathbb Q(\beta),\qquad d=[K:\mathbb Q]\ll ns,\qquad
                     H=\ln M(\beta)\le 2s .
~~~

Fix a prime of $K$ at that reduction. Since $p$ divides the nonzero norm of $\beta^r-1$, we have $\ln p\le d\ln2+rH$, so $r>2W$ by decreasing $c$.

We can assume there are at least two solutions of (1). Fix one, $`(e^0,v_0)`$. For each other solution put $u=e-e^0$ and $`w=v-v_0`$. Then $u\ne0$ since $r>2W$. Form

~~~math
     R(Z)=\prod_{u_j>0}(1+Z\beta^j)^{u_j}
             -\beta^w\prod_{u_j<0}(1+Z\beta^j)^{-u_j}
                  \in\mathcal O_K[Z].
~~~

The polynomial has degree at most $2h$. Its reduction at the chosen prime is nonzero since the two sides have disjoint roots and at least one side has positive degree. The reduction vanishes at $a$. For every embedding $\sigma$ of $K$ the sum of absolute coefficients of $\sigma R$ is at most

~~~math
       C_\sigma=2^{2h+1}
          \exp\big((2h+2)W\big|\ln|\sigma\beta|\big|\big).
~~~

In particular

~~~math
       4h\sum_\sigma \ln C_\sigma
           =4h\big((2h+1)d\ln2+(4h+4)WH\big)
           \ll h^2 C n s <\ln p .                                   \tag{5}
~~~

Here $c$ can be chosen independent of $h,C$. A nonzero coefficient of any $R$ cannot vanish on reduction, by its norm bound in (5).

Choose one such polynomial $`R_0`$ and write $`l_0`$ for its leading coefficient. Over a splitting field choose a prime extending the given one. Since $`l_0`$ is a unit there, all the roots are integral at this prime and some root $\alpha$ reduces to $a$. We claim that $R(\alpha)=0$ for **every** $R$ on the list.

To see this, consider the lowest nonzero coefficient of

~~~math
          \mathop{\mathrm{Res}}_Z(R_0(Z),R(Z)+T)
             = l_0^{\deg R}\prod_{\rho:\ R_0(\rho)=0}(R(\rho)+T)
~~~

as a polynomial in $T$, counting roots with multiplicities. This coefficient is an algebraic integer in $K$. If $R(\alpha)\ne0$, it occurs in the product of all nonzero $R(\rho)$ giving this coefficient up to the leading factor. The coefficient would vanish on reduction since $R(\alpha)$ does. Its absolute value under $\sigma$ is at most

~~~math
      C_\sigma^{\deg R_0}
       \left(|\sigma l_0|
          \prod_{\rho:\ (\sigma R_0)(\rho)=0}\max(1,|\rho|)\right)^{\deg R}
                  \le C_\sigma^{4h}.
~~~

The last step uses the Mahler measure bound by the coefficient sum. This contradicts (5), proving the claim even if some other roots are common to the two polynomials.

All factors used in the original solutions are nonzero at $\alpha$ since they have nonzero reductions. Thus for a single nonzero $\tau$, defined by the first solution, all of them satisfy

~~~math
               \prod_j(1+\alpha\beta^j)^{e_j}=\tau\beta^v.            \tag{6}
~~~

Moreover $\alpha^2\beta^{i+j}\ne1$ on distinct indices in each support by (1).

## Counting the exponent lists

Order the distinct occupied indices as $`j_1<\cdots<j_l`$ and fix their nonzero exponents $`e_{j_i}=a_i`$. There are at most $4^h$ such ordered lists of exponents including the choices of $l$, by counting compositions of each weight with signs. Write (6) as

~~~math
      \prod_{a_i>0}(1+\alpha\beta^{j_i})^{a_i}
        -\tau\beta^v\prod_{a_i<0}(1+\alpha\beta^{j_i})^{-a_i}=0 .
~~~

Expanding with repetitions gives at most $M$ labeled terms $`c_t\beta^{L_t(j_1,\ldots,j_l,v)}`$, with $`c_t`$ fixed and nonzero and $`L_t`$ integral linear forms. Partition the terms into minimal vanishing blocks, with at most $M^M$ possible partitions. In each block fix a pivot and divide by its negative. The resulting nondegenerate unit equation fixes the list of ratios of powers of $\beta$ to one of at most $U$ possibilities. Indeed the ratios belong to the direct product of at most $M$ copies of the cyclic group generated by $\beta$. Apply [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2), with the ratios of the fixed coefficients absorbed into the equation. This is the [unit-equation step for sparse products](../2026-12-16/how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md#the-native-multiplicative-bound).

Since $\beta$ is nontorsion, each ratio determines the integer value of $`L_t-L_{\rm pivot}`$. It remains to prove that these differences span the full linear dual on the $l+1$ variables. Then there is at most one tuple per choice, giving (2).

### Why no exponent can move

Suppose instead a nonzero integer vector $`(w_1,\ldots,w_l,w_0)`$ annihilates all the differences. At a solution put $`c_i=\alpha\beta^{j_i}`$. Substituting $`\beta^{j_i}T^{w_i}`$ and $`\beta^v T^{w_0}`$ for the corresponding powers preserves the vanishing of each block, as every term in it gains the same Laurent monomial. Consequently

~~~math
                  \prod_i(1+c_i T^{w_i})^{a_i}
                                =\tau\beta^v T^{w_0}                  \tag{7}
~~~

identically as rational functions. If all $`w_i`$ for $1\le i\le l$ vanished, (7) would give $`w_0=0`$. For each moving index set

~~~math
        s_i=\mathop{\mathrm{sgn}}(w_i),\qquad m_i=|w_i|,\qquad
                                b_i=c_i^{s_i}.
~~~

Remove constants and monomials to obtain factors $`1+b_iT^{m_i}`$. Make a graph on these factors by joining two with a common complex root. On each connected component the product with powers $`a_i`$ is one. Indeed (7) implies all nonzero zeros and poles cancel within that component, and the product has value one at zero.

If two factors share a root, then $`b_i^{m_j}/b_j^{m_i}`$ is a root of unity, by raising their defining equations to the two powers. This property holds throughout a component by transitivity in the multiplicative group modulo torsion. In particular among factors of the same degree in the component there is at most one of each orientation $`s_i`$. Two of the same orientation would have ratio of coefficients $`\beta^{\pm(j_i-j_j)}`$, which is nontorsion.

In a component take the least degree $m$. The coefficient of $T^m$ in the formal logarithm of the product is zero, so there must be two factors $i,j$ of degree $m$ of opposite orientations, say $`s_i=1`$, $`s_j=-1`$. We have $`a_i b_i+a_j b_j=0`$. The quotient $`b_i/b_j`$ is a rational root of unity, hence $1$ or $-1$. The first would give $`\alpha^2\beta^{j_i+j_j}=1`$, excluded above.

If $`b_i/b_j=-1`$, then $`a_i=a_j`$ and $`\alpha^2\beta^{j_i+j_j}=-1`$. For any factor $t$ of degree $2m$ in this component, $`b_t/b_i^2`$ is a root of unity. In fact its square is $-1$, because

~~~math
     b_t^2=-\beta^{s_t(2j_t-j_i-j_j)},\qquad
                          b_i^4=\beta^{2(j_i-j_j)} .
~~~

The quotient $`b_t^2/b_i^4`$ can be torsion only if the exponent of $\beta$ cancels. Now take the coefficient of $T^{2m}$ in the same formal logarithm and divide by $`b_i^2`$. It equals

~~~math
                 -a_i+\sum_{t:\ m_t=2m} a_t b_t/b_i^2
~~~

with the sum inside the component. No degree strictly between $m$ and $2m$ divides $2m$. The sum is purely imaginary, whereas $`a_i`$ is a nonzero integer. This contradiction proves full rank.

The theorem therefore gives positive growth from more than $`B_h`$ distinct relations at even one translate. It leaves open whether sufficiently many relations must occur for all remaining multipliers.
