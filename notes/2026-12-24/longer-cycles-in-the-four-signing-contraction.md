# Longer cycles in the four-signing contraction

## A ring of copies

Let $q\ge4$ be even. Start at depth one with a single gate with two inputs and two outputs. To increase the depth, take $q$ copies of the preceding network, indexed cyclically. Label the two output wires of each last gate left and right. For every last gate in every copy, join its right wire and the left wire of the corresponding gate in the next copy as the inputs of a new gate. At depth $L$ the width and number of gates are

~~~math
                  w=2q^{L-1},\qquad g=Lw/2.
~~~

For a nonempty set $`A\subseteq\{\pm1\}^m`$ use $`T_{abcd}=\mathbf1_{abcd=\mathbf1}`$ with componentwise multiplication and

~~~math
                 \Lambda=\max_{\|u\|_2=1}T(u,u,u,u).
~~~

Let $`Z_L`$ count assignments of elements of $A$ to the wires such that $T=1$ at each gate. Then

~~~math
                              Z_L\ge\Lambda^g.                        \tag{1}
~~~

Indeed take a nonnegative maximizer $u$ and weight the two outer levels by $u$ on each wire, giving $`Z_L(u)\le Z_L`$. As in the [positive contraction](the-fourth-moment-of-arbitrary-weights-on-the-returning-signings.md#a-positive-contraction), the matrix $`K_{ab}=\sum_{c,d}T_{abcd}u_cu_d`$ is positive semidefinite and $Ku=\Lambda u$. In fact $K$ is the Gram matrix of the translates of $u$ extended by zero to the sign group, and the eigenvector identity follows by stationarity on the real sphere.

At depth $L\ge2$ put $h=w/(2q)$, $M=K^{\otimes h}$ and $v=u^{\otimes h}$. In one preceding copy weight only its inputs, and let $V$ be the matrix of counts with prescribed left and right output tuples. It is symmetric by swapping the outputs of the last gates. Closing the ring gives

~~~math
 \begin{aligned}
 Z_L(u)&=\mathop{\mathrm{tr}}((VM)^q)
       =\mathop{\mathrm{tr}}\big((M^{1/2}VM^{1/2})^q\big)
       \\ &\ge (v^\top M^{1/2}VM^{1/2}v)^q
        =\Lambda^{hq} Z_{L-1}(u)^q .
 \end{aligned}
~~~

The inequality uses symmetry, even $q$ and $`\|v\|_2=1`$. Since $hq=w/2$ and $`Z_1(u)=\Lambda`$, induction proves (1).

## Girth and the entropy of sign patterns

Take the gates as vertices and internal wires as edges. This simple bipartite graph has girth at least eight. To see this, consider the highest layer visited by a simple cycle, in the corresponding recursive copy. Each visit crosses between consecutive preceding copies. There must be at least two visits. With at least three visits a cycle of length at most six would lie entirely in the highest two layers, which form disjoint cycles of length $2q$. With two visits the crossings must return across the same interface. The two highest gates are distinct, so their neighbors on each side are distinct gates in the same layer. Connecting them costs at least two edges on each side in addition to the four crossing edges.

Now give each wire a single sign, requiring product one at each gate. Let $X$ have any law supported on a nonempty set $B$ of such configurations, and let $r$ be the rank of $B$ over $\mathbb Q$. Then in nats

~~~math
 \boxed{\displaystyle
   \mathsf H(X)\le r\ln2-\frac25\ln(4/3)
                      \left(r-w-\frac{2g-w}{8}\right)_+.}             \tag{2}
~~~

Regard the wires as linear forms on $`\mathop{\mathrm{span}} B`$. Let $U$ be the span of the forms already revealed, initially zero. At a gate let $j$ be the rank of its four forms modulo $U$ and $h$ the number of nonzero forms there, counting wires. The image of the common kernel of $U$ on the four coordinates is a fixed $j$-dimensional space. Given revealed values, the gate signs lie in a translate of this space. Any translate contains at most $2^j$ sign vectors by projection onto independent coordinates.

While some gate admits **no** translate containing $2^j$ legal sign vectors, reveal its four wires and enlarge $U$ by their forms. This order depends only on the spaces. Each step increases the dimension by $j$ and costs at most

~~~math
                 j\ln2-\frac25\ln(4/3)(j-h/8)                       \tag{3}
~~~

in conditional entropy. Indeed for $j=1,2$ there are at most one and three possibilities respectively. For $j=3$ an affine hyperplane meets at most six of the eight legal sign vectors, which are four independent antipodal pairs. If $h=3$ a coordinate is fixed, leaving at most four possibilities by parity. For $j=4$ there are only eight possibilities. These bounds give (3), with equality in the numerical comparison at $j=3,h=4$.

At termination each gate has a full translate. On that translate choose $j$ independent coordinates. Each remaining coordinate is affine in the chosen signs and takes values in $`\{\pm1\}`$ on their entire cube. It is constant or a signed copy of one sign, as follows by squaring and comparing the linear and quadratic coefficients on the cube. Parity forces each independent sign to occur an even number of times. Thus the nonzero wire forms modulo $U$ can be paired at every gate, equal up to sign within a pair. The witnessing translates need not be simultaneously realizable.

Following the pairs partitions the surviving wires into paths between outer wires and closed trails. Each part contributes at most one dimension modulo $U$. A closed trail uses at least eight internal wires by girth. Initially there are $2w$ outer and $2g-w$ internal wires. Each step removes at least its $h$ nonzero wires from future consideration. Charging $1/2$ per surviving outer wire and $1/8$ per surviving internal wire therefore gives

~~~math
            r-\dim U\le w+(2g-w)/8-\sum_{\rm steps}h/8.
~~~

The remaining conditional entropy is at most $(r-\dim U)\ln2$ by completing the revealed forms to a basis with wire coordinates. Sum (3) and use $`\dim U=\sum_{\rm steps}j`$ to prove (2).

In particular at $r/g\to1/2$ and $L\to\infty$ the upper bound on entropy per gate is $\frac12\ln2-\frac1{10}\ln(4/3)+o(1)$. This excludes the [independent four-cycle value](the-rank-of-sign-patterns-in-a-butterfly-network.md#a-family-with-independent-cycle-signs) at the same normalized rank while retaining (1).

## Testing selected outgoing products

Put $c=\ln((1+\sqrt5)/2)$ and $d=r/g$. A complementary bound is

~~~math
 \boxed{\displaystyle
    \frac{\mathsf H(X)}g\le
          \min\big\{\ln2-c+(2c-\ln2)d,\quad 2c-\ln2+(\ln2-c)d\big\}
             +\left(\frac3L+\frac{1-1/L}{q}\right)\ln2.}              \tag{4}
~~~

Expose the input level, then the internal levels in order, one cycle at a time in a fixed order, and finally the output level. Each internal cycle consists of $2q$ wires from one ring. Its signs, in cyclic order, have the form

~~~math
          (x_i,p_i x_i)_{i=1}^q,\qquad R_i=p_i x_i x_{i+1}
                            \quad (x_{q+1}=x_1).
~~~

The $`p_i`$ are known incoming gate products and the $`R_i`$ are outgoing gate products. For a cycle $C$ let $`V_C`$ be the projection onto its wires of the vectors in $`\mathop{\mathrm{span}}B`$ vanishing on all earlier wires. Its dimension is the rank increase, so $`\sum_C\dim V_C\le r`$. Given the past, the signs lie in a translate of $`V_C`$.

Use the basis with two vectors $(1,1),(1,-1)$ on each incoming pair. Fix $`\dim V_C`$ coordinate positions in this basis giving an injective projection of $`V_C`$. Let $`n_j(C)`$ count pairs with $j$ selected positions for $j=0,1,2$. At a pair with one selected position prescribe the sign corresponding to it. Let $`M_C`$ count disagreements of the incoming products with these prescriptions. The possible $x$ lie in an affine space of dimension at most

~~~math
                         n_2(C)+n_1(C)-M_C.                          \tag{5}
~~~

Indeed the difference of two choices uses only the basis position $`(1,p_i)`$ at pair $i$. The selected coordinates must still separate all vectors in this restricted direction space.

While the current affine space has dimension at least two, choose adjacent coordinates whose linear parts on its direction space are unequal up to sign. Such a pair exists since otherwise all coordinate forms would span at most one dimension. Test the corresponding $`R_i`$. Either answer imposes $`x_{i+1}=p_i R_i x_i`$, cutting dimension by one. Choose the first eligible pair at every step, so the indices require no extra information. A tested pair cannot be chosen again. At most (5) tests leave at most two possible sign vectors, costing at most $\ln2$ further nats.

If the outgoing product has a prescription at the next level, its conditional entropy at the test is at most

~~~math
          \ln(1+e^{-c})+c\,\Pr(\text{disagreement}\mid
                   \text{past and earlier answers})
           =c+c\,\Pr(\text{disagreement}\mid
                   \text{past and earlier answers}).
~~~

This is the two-point entropy bound with weights $1,e^{-c}$. For an unprescribed product use $c+(\ln2-c)$. All outgoing products at the last internal level are unprescribed.

Apply the chain rule along the decision trees. In expectation the extra disagreement charge on a prescribed product is $c$ times the probability it is tested and disagrees. This is at most $c$ times its unconditional disagreement probability. Every such product enters just one next cycle, so these charges are covered by the negative terms $`-c\,\mathbb E M_C`$ from (5). Likewise the number of unprescribed tests is at most $`\sum_C(n_0(C)+n_2(C))+w/2`$, allowing also the first incoming products in this upper bound. Thus apart from the completion bits and the boundary allowance $(\ln2-c)w/2$, the internal entropy is at most the sum over cycles of

~~~math
 \begin{aligned}
 c(n_2+n_1)+(\ln2-c)(n_0+n_2)
       &\le \min\big\{(\ln2-c)q+(2c-\ln2)\dim V_C,
       \\ &\hspace{43mm} (2c-\ln2)q+(\ln2-c)\dim V_C\big\}.
 \end{aligned}
~~~

Here $`\dim V_C=2n_2+n_1`$ and $3c\ge2\ln2$, so the boundary allowance is covered by either constant term times $w/2$. There are $(g-w/2)/q$ cycles. The input and final levels together cost at most $(3w/2)\ln2$ since at the final level only one sign per gate is free given the past. Summing proves (4).
