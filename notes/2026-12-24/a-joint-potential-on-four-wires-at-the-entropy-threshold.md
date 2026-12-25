# A joint potential on four wires at the entropy threshold

## A bound for varying rank prices

Use the [butterfly network and exposure order](the-rank-of-sign-patterns-in-a-butterfly-network.md#an-entropy-bound-for-arbitrary-sign-laws). There are $w=2^L$ wires per level and $g=Lw/2$ gates, each preserving the product of its two signs. Let $X$ have any law on a nonempty set $B$ of legal configurations of rank $r$ over $\mathbb Q$. The internal levels split into cycles $C$ of four wires each. Their rank increments $`d_C`$ satisfy $`\sum_C d_C\le r`$.

For $1\le x\le2$ define

~~~math
\begin{aligned}
 B_0(x)&=x^2, & B_1(x)&=\max(4,5x/2,7x^2/4),
 \\ B_2(x)&=\max(16/x^2,10/x,6+x^2/4,4x,5x^2/2),
 \\ B_3(x)&=\max(16/x,10,4x^2), & B_4(x)&=16.
\end{aligned}
~~~

We prove the simultaneous bounds

~~~math
 \mathsf H(X)\le \tfrac74 w\ln2+\tfrac12\sum_C\ln B_{d_C}(x),
 \qquad
 \frac{\mathsf H(X)-a r}{g}
 \le \frac{7\ln2}{2L}
       +\min_{1\le x\le2}\max_{0\le d\le4}
          \left(\frac{\ln B_d(x)}4-\frac{ad}2\right)                 \tag{1}
~~~

for every $a\ge0$. The second follows from the first since there are at most $g/2$ cycles and the maximum is nonnegative. One can thus choose the parameter separately for each site in a family with varying rank prices.

For $`a_* = \tfrac12\ln(7/4)\le a\le\ln2`$, take $x=2e^{-a}\in[1,4/\sqrt7]$. Then $`B_d(x)\le x^2(2/x)^{2d}`$ by substitution, checking each monomial after division at the right endpoint. Thus

~~~math
 \frac{\mathsf H(X)-a r}{g}\le\frac{7\ln2}{2L}+\frac{\ln2-a}{2}.      \tag{2}
~~~

The leading constant is sharp, including at $a=1/3$. Give an independent fair sign to each internal four-cycle, each input pair and each output pair, constant on that group. Every gate product equals one and the disjoint groups give $r=w+(L-1)w/4$ independent coordinates with $\mathsf H(X)=r\ln2$. For $a\ge\ln2$ the elementary bound $\mathsf H(X)\le r\ln2$ follows by projecting onto $r$ independent coordinates.

## The potential of one cycle

Order levels from left to right and fix an order of the cycles in each. Let $V$ be the projection to the cycle of the vectors in $`\mathop{\mathrm{span}} B`$ vanishing on all preceding wires. Its dimension is $`d_C`$ by rank-nullity. At every fixed past the possible outputs lie in a translate of $V$. With known incoming products $p,q$ these outputs are

~~~math
      Y=y u_p+z v_q,\quad
      u_p=(1,p,0,0),\quad v_q=(0,0,1,q),\quad
      R=yz,\quad S=pqR,
~~~

where $y,z$ are signs and $R,S$ are the two outgoing products. A cell $(p,q)$ has axes $`u_p,v_q`$ and diagonals $`u_p\pm v_q`$. Put $u=4/x^2$. Use this table to define a retained bit and a weight $W(p,q)$.

| Vectors in $V$ at the cell | Retain $R$ | Maximum choices after retention | $W(p,q)$ |
| --- | --- | ---: | ---: |
| Both axes | yes | 2 | $4u$ |
| One axis | yes | 1 | $u$ |
| Neither axis, some diagonal | no | 2 | $4$ |
| Neither axis, no diagonal | no | 1 | $1$ |

Indeed two choices differing in just one sign force its axis into $V$, and two differing in both force a diagonal. The log of the number in the third column plus $\ln(2/x)$ for a retained bit equals $\frac12\ln W(p,q)$.

Define the incoming potential $`\Phi(p,q)=\tfrac12\ln(B_{d_C}(x)/W(p,q))`$. For any subset $J$ of the two product coordinates, let $F$ be its minimum over the remaining signs. With independent fair signs in $J$ we have

~~~math
             \mathbb E e^{-2F}\le x^{-|J|}.                          \tag{3}
~~~

Equivalently $`x^{|J|}`$ times the average of the cell weights maximized over omitted coordinates is at most $`B_{d_C}`$. This includes nonnegativity of $\Phi$ for $J=\varnothing$. Here is the verification, using the four axes as a basis.

* Dimensions zero and four give constant weights $1$ and $4u$.
* In dimension one a single axis gives $u,u,1,1$, with all tests bounded by $4$. Otherwise at most one cell has weight $4$, with the others $1$.
* In dimension two a cell with both axes gives the matrix with rows $(4u,u),(u,1)$ up to permutations. The three tests give the first three terms of $`B_2`$. Otherwise all weights are at most $4$. Without axes there are at most two diagonals in distinct cells, since any three are independent by eliminating a basis vector appearing only once and then repeating. Thus the full test costs at most $5x^2/2$. With just one axis the other row or column has at most one diagonal by independence, giving full test at most $2+5x^2/4\le6+x^2/4$. Two axes on the same gate give four weights $u$.
* In dimension three at most two cells have both axes. With two, the remaining weights are $u,u$. With one, the others are at most $u,u,4$ in some order. The full tests cost at most $10$ and $6+x^2\le10$ respectively. Without such cells the full test costs at most $4x^2$. All smaller tests cost at most $4ux$.

## Passing the potential through a level

Fix all earlier levels. Every retention decision for this level is known. Given all $k$ retained bits, the number of choices for the level is at most the product of the third column entries, by counting in exposure order. Let $T$ be the sum of incoming potentials at the next level, taking constant $\ln x$ per four wires at the final boundary. Lower bound $T$ by $`T_0`$ obtained by minimizing each potential over all product signs from cycles without retained bits.

For **independent fair** retained bits the two product signs entering any next cycle come from distinct current cycles, since current cycles vary bits $b,b+1$ and the next pair of gates differ in bit $b+2$. Each retained bit enters exactly two factors of $`e^{-T_0}`$, as itself or a fixed multiple. Hence

~~~math
    \mathbb E_{\rm fair} e^{-T_0}
       \le \prod_{\rm next\ cycles}(\mathbb E_{\rm fair}e^{-2F})^{1/2}
       \le x^{-k}.
~~~

For the first inequality integrate one bit at a time, applying Cauchy–Schwarz to its two factors and replacing each by its quadratic mean in this bit. Iteration gives the full quadratic means. At the final boundary the same bound follows from $k\le w/4$.

For the actual conditional distribution of retained bits the entropy minus $`\mathbb E T_0`$ is at most $`\ln\sum e^{-T_0}\le k\ln(2/x)`$ by nonnegative divergence. Adding the completion costs bounds the conditional entropy of this level minus $\mathbb E T$ by $`\sum_C\tfrac12\ln W(p,q)`$. Add the incoming potentials, average and sum over levels. Internal potentials cancel. Discard the nonnegative initial potential and pay at most $(w/4)\ln2$ at the final boundary. The input and final levels cost at most $(3w/2)\ln2$ together, proving (1), also directly for $L=1$.

## A linear bound after exponentiating

Put $D=2r/g$. For $1+1/\sqrt2\le t\le 1/(2((7/4)^{1/4}-1))$ we get

~~~math
    \exp\left(\frac{\mathsf H(X)}g-\frac{7\ln2}{2L}\right)
            \le\sqrt2\left(1+\frac{D-1}{2t}\right).                  \tag{4}
~~~

On $[0,1]$ use $2^{D/2}$ and on $[1,2]$ use $\sqrt2(7/4)^{(D-1)/4}$ from (2). On $[2,4]$ use $2(7/25)^{(4-D)/12}$ from (1) with $x=8/5$, since the five entries are $64/25,112/25,166/25,256/25,16$, each at most $16(7/25)^{(4-d)/3}$. This third bound at $2$ is at most $\sqrt2(7/4)^{1/4}$ by raising to the twelfth power. Each exponential is convex and the endpoints satisfy (4). Beyond $4$ use the total count $2^{g+w}$.

At $t=5/2$ the right side equals $(6\sqrt2/5)(1+(D-2)/6)$. The coefficient $6\sqrt2/5$ is optimal in this form as $L$ grows, since independent cycle signs have $D\to1$ and $\mathsf H(X)/g\to(\ln2)/2$.
