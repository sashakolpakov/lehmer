# A sparse multiple for every binary coefficient mask read by a fixed number of states

Fix positive integers $s$ and $J$, a nonnegative integer $e$ and a constant $C\ge1$. Suppose a nonzero binary polynomial $G$ is the sum modulo two of at most $e$ individual monomials and at most $J$ blocks of the following kind. A block has its own automaton on at most $s$ states. Feed it the $k$ binary digits of $i$ in order from least to most significant, including zeros, and write $`f(i)\in\{0,1\}`$ for its output. The block is
```math
       T^b\sum_{0\le i<2^k}f(i)T^{hi},\qquad h\in\mathbb Z\setminus\{0\}.
```
All the possible exponents in each block and all the individual monomials belong to $[0,Cd]$, for a positive integer $d$. The choices of rules, shifts, strides, lengths and individual positions can vary with the input. Negative strides include reversed words. A rule reading the digits in the opposite order gives the same class with linear representations, by transposing its transition matrices and swapping the end vectors.

**There exist constants $K$ and $A$ depending only on $s,J,e,C$ such that $G$ divides a nonzero binary polynomial of at most $K$ terms and degree at most $Ad$.** The divisibility includes every multiplicity. Computing nullspaces of matrices over $\mathbb F_2(T)$ produces such a polynomial. For a fixed rule size the relevant determinant formulas form a finite list.

Consequently take any monic irreducible nontorsion unit polynomial $P$ of degree $d$ over the integers. If its binary reduction divides such a $G$, then $\ln M(P)\ge c(s,J,e,C)>0$. A fixed positive fraction of the original positions have distinct binary sums at every width for its algebraic roots and at every prime prefix with the marked-factor transfer. Coefficient magnitudes of $P$ do not enter. In particular the result applies when the parity word of $P$ itself, padded to the next power-of-two length, is decided by a bounded number of states, even after an arbitrary bounded number of flips. The full marked degree is detected without assuming a lower bound on any gcd. [Sparse divisibility and the all-width selection bound](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

The classical automatic-sequence theorem concerns algebraicity of an infinite series in finite characteristic. Here the assertion concerns an exact multiple of a finite polynomial, with a bound on its number of terms independent of the input length. The following argument uses only rational matrices. [Allouche, *Finite automata and arithmetic*](https://www.mat.univie.ac.at/~slc/opapers/s30allouche.html)

## The matrix identity for a complete block

Work over $K_0=\mathbb F_2(X)$. Write $\sigma$ for squaring entries, so that $\sigma D(X)=D(X^2)$. With digit transition matrices $A_0,A_1$, an initial row $u$ and terminal column $v$, put
```math
 M(X)=A_0+XA_1,\qquad
 B_j(X)=M(X) M(X^2)\cdots M(X^{2^{j-1}}),\qquad B_0=I .
```
Expanding the product shows that $uB_k(X)v$ is exactly the indicated block before shifting and taking its stride. This also holds for any binary matrices of size at most $s$ and any binary end vectors. In this more general case outputs count paths modulo two.

The column spaces of the $B_j$ descend, since $B_{j+1}=B_j\sigma^j M$. Once two consecutive spaces are equal they stay equal, since $B_{j+1}=M\sigma B_j$ and squaring equal column spaces gives equal spans of squared columns. Therefore $`\mathop{\mathrm{im}}B_s=\mathop{\mathrm{im}}B_{s+1}`$. Choose a matrix $E$ of independent columns spanning this space and write $B_s=ED$. If its dimension $r$ is zero all blocks of length $k\ge s$ vanish. Otherwise there is an invertible rational $r$ by $r$ matrix $N$ with $M\sigma E=EN$, by equality of the column spaces and rank $r$. For $k=s+l$ one obtains
```math
 B_k=E N_l\sigma^l D,\qquad
 N_l=N\sigma N\cdots\sigma^{l-1}N .
```
This follows by iterating $B_{j+1}=M\sigma B_j$, starting at $B_s$. The choices of $D,E,N$ can be fixed once for each pair of digit matrices. For $k<s$ the complete block has boundedly many terms and can be counted among the individual monomials. A block with $k=0$ is a single site irrespective of its stride.

For every $i\ge0$ the two decompositions of $N_{i+l}$ give
```math
          \sigma^i N_l=N_i^{-1}N_l\sigma^l N_i.                    \tag{1}
```
Thus every fixed Frobenius power of the scalar $uB_kv$ is a linear combination of the same $r^2$ entries of $N_l$. If $Y=X^{2^l}$, its coefficient row is read off from
```math
   \sigma^i(uE)(X)\, N_i(X)^{-1}\ N_l(X)
             \ N_i(Y)\, (\sigma^i(Dv))(Y).                           \tag{2}
```
The coefficients are sums of products of fixed rational functions in $X$ and $Y$ separately. For bounded $i$ their numerator and denominator degrees in each variable are bounded in terms of $s$ and $i$. All necessary denominators are products of nonzero univariate polynomials in these variables. They remain nonzero under the substitutions used below.

## Extracting a short multiple including edits, dilations and reversed blocks

Take as a column of unknowns the entries of each of the at most $J$ matrices $N_l(T^h)$ from the large blocks, and one extra coordinate equal to one. Its length $m$ is at most $Js^2+1$. Formula (2), with $X=T^h$, $Y=T^{h2^l}$ and the shift factor $T^{b2^i}$, expresses $G^{2^i}$ as a row applied to this column. Absorb the Frobenius powers of the individual monomials and small blocks in its last coordinate.

Use the $m+1$ rows with $0\le i\le m$. A common nonzero scalar clears all denominators and negative powers of $T$. Each resulting entry is a polynomial whose term count is bounded in terms of $s,J,e$ and whose degree is $O_{s,J,e,C}(d)$. Indeed only boundedly many fixed polynomials are multiplied or added. For large blocks $k\ge1$ the input span bounds $|h|(2^k-1)\le Cd$ and $0\le b\le Cd$, so every monomial substitution and shift costs $O_C(d)$ in absolute exponent. Negative exponents can be removed by a common monomial of the same order. The common scalar need not itself have bounded degree independent of $d$.

There is a nontrivial dependence among these $m+1$ rows over $\mathbb F_2(T)$. Choose independent rows, an equal number of columns on which their minor is nonzero, and one further row. The signed maximal minors on these columns give a dependence on the full rows, since restriction to the chosen columns is injective on their span. In particular the coefficient of the additional row is nonzero. These minors $c_i(T)$ still have boundedly many terms and degree $O_{s,J,e,C}(d)$. Rows omitted from the dependence have coefficient zero. Computing the ranks after all substitutions permits coincident exponents and cancellations.

The row dependence gives $\sum_i c_iG^{2^i}=0$. If $i_0$ is the least index with $c_{i_0}\ne0$, divide by $G^{2^{i_0}}$. Every later summand is divisible by $G$, hence $G\mid c_{i_0}$. This produces the asserted nonzero multiple and finishes the proof.

### Cutoffs with a bounded number of runs in their binary digits

The same sparse-multiple bound applies to the first $n$ terms of an infinite automatic coefficient sequence whenever the binary expansion of $n$ has at most a fixed number $j$ of runs of ones and $n=O(d)$. Each aligned interval $[m2^k,(m+1)2^k)$ yields a complete block. In a least-significant-digit rule the high bits of $m$ change only the terminal output vector, after the low $k$ digits have been read. Use the usual leading-zero-insensitive representation, obtainable from a fixed automaton by treating leading zeros separately, including the value at zero.

For the decomposition, write the highest run of $n$ as $2^{b+1}-2^c$ and the remainder as $u<2^c$. The prefix through that run is the difference of the aligned blocks $[0,2^{b+1})$ and $[2^{b+1}-2^c,2^{b+1})$. The remaining prefix of length $u$ starts at a multiple of $2^c$, so its own decomposition stays aligned after translation. Induction uses at most $2j$ complete blocks and all their sites lie below $2n$. Subtraction is addition modulo two. This allows truncation lengths arbitrarily far from a power of two while keeping a uniform bound at fixed $j$.

## Avoiding primitive collisions on truncated words regardless of their span

There is also a selection result on the original positions for **arbitrary cutoff lengths** of ordinary infinite automatic sequences. Here a rule accepts or rejects the standard binary representation of a nonnegative integer, independently of any padding. Fix a state bound $s$, a number of blocks $J$, a number of arbitrary sites $e$, and $L\ge1$. At arity $t$, allow the following supports of size $t$.

* In each of at most $J$ rules take the first at most $\lceil Lt\rceil$ accepted integers, or all of them if there are fewer. Map them by an arbitrary affine map $i\mapsto b+hi$ with integer coefficients.
* Choose any subset of this union and add at most $e$ sites anywhere.

On any marked power input one can retain a fixed positive fraction of any nonnegative site weights while simultaneously excluding every primitive signed collision of this type. In particular, if every inclusion-minimal signable support on the input has such a description, all binary subset sums on the retained positions are distinct. There is no comparison between the span of any collision and the marked degree. The affine copies may overlap. One can omit any proportion of the candidate sites, subject to the stated candidate budget.

To prove this, the $`m`$th accepted integer of an $s$-state rule, if it exists, is at most $\exp(O_s(m+1))$. In fact a finite accepted language on canonical representations has bounded maximum word length by pumping. For an infinite language take an accepted word with a loop after the leading digit, and pump that loop. This supplies an accepted integer in each of an arithmetic progression of lengths. The loop and the initial length have bounded size in terms of $s$, since there are finitely many rules and the leading-digit convention is regular. One can reverse the reading order using the finite subset construction. It follows that all candidate coordinates are at most $\exp(O_{s,L}(t))$.

Use two formal integer coordinates per affine copy, with the point $(i,1)$ in that pair and zero in all other pairs. Add one separate unit vector per arbitrary site. A linear form on these $2J+e$ coordinates specifies all shifts, strides and extra locations. Select representatives once where images overlap. There are $O_{J,L,e}(t)$ candidate vectors, so all subcollections and sign choices give at most $\exp(O_{s,J,L,e}(t))$ templates. The signed-template theorem for primitive returns now bounds the number of realized supports of size $t$ up to translation by $B^{t-1}$ with $B$ fixed. Sampling sites independently with sufficiently small fixed probability and deleting one site from each surviving return gives the asserted weighted selection as in that theorem. [Signed-template count and weighted deletion](avoiding-all-minimal-returns-of-bounded-additive-doubling.md#counting-exponent-sets-from-signed-polynomials)

This proof works for any fixed finite library of increasing sequences with $`m`$th entry at most $\exp(O(m+1))$. It applies, for instance, to arbitrary subsets occupying a positive proportion of the first $Lt$ powers of two after an arbitrary translation and dilation, with boundedly many arbitrary extra sites. Such templates may have exponentially large gaps and unbounded additive doubling. The sparse-multiple theorem above instead gives an all-width bound from **one** polynomial whose parity has the specified description. The primitive-return statement here gives simultaneous avoidance over the entire class.

## An irreducible reciprocal mask in degree 256

For $N=2^k$, let $r(i)$ be the parity of the number of occurrences of two adjacent ones in the binary digits of $i$, counting overlaps. Two bits of state, the preceding digit and the parity so far, compute $r(i)$. Set $U_k(T)=\sum_{i<N}r(i)T^i$. There is an explicit ten-term bound here for $U_k$ itself. Take $k\ge1$, put $S=T^N$, $Y=T^{N/2}$, and work over the binary field. The low-bit and high-bit recursions give respectively
```math
 U_{k+1}=(1+T)U_k^2+T^3(1+S^2)/(1+T^4),\qquad
 U_{k+1}=(1+S)U_k+SY(1+Y)/(1+T).
```
Indeed appending a low one toggles the parity exactly when the preceding word is odd. Adding a leading one toggles the parity exactly on the upper half of the preceding block. Hence
```math
  A U_k^2+B U_k+C_0=0,\qquad
  A=(1+T)^5,\quad B=(1+S)(1+T)^4,\quad
  C_0=T^3(1+S^2)+SY(1+Y)(1+T)^3 .
```
For an error polynomial $V$ of at most $e$ terms and degree below $N$, the nonzero mask $U_k+V$ divides $C_0+AV^2+BV$. If this last polynomial vanishes identically, divide the homogeneous equation for $U_k+V$ by that mask to see that the mask divides $B$. This gives a nonzero multiple of at most $10+8e$ terms and degree at most $2N+5$, uniformly over the positions of the errors.

For $N=128$ form the reciprocal binary polynomial
```math
  G=1+T^N+T^{2N}+U_k(T)+T^{2N}U_k(T^{-1})+T^{33}+T^{2N-33}.
```
PARI/GP checks irreducibility exactly. Every monic integer signing with constant term one on this support is therefore irreducible. None is cyclotomic. Indeed if a cyclotomic polynomial of degree 256 reduced to an irreducible modulo two, the odd part $v$ of its index would satisfy $\varphi(v)=256$ and $2$ would generate the group of units modulo $v$. The index has 2-adic valuation at most one since higher powers give repeated factors. An odd $v$ with cyclic unit group and positive even totient is a prime power, as two distinct odd prime divisors already yield two independent elements of order two by the Chinese remainder theorem. The totient forces its exponent to be one and its prime to be 257. But $2^8=-1\bmod257$, so its order is 16. This proves that the uniform theorem applies to every signing of this support, including all reciprocal signings. The theorem itself applies across all block lengths, choices of boundedly many edits, and all their qualifying marked factors.

~~~gp
N=128; r(i)=hammingweight(bitand(i,i>>1))%2;
u=sum(i=0,N-1,r(i)*x^i);
v=sum(i=0,N-1,r(i)*x^(2*N-i));
g=(1+x^N+x^(2*N)+u+v+x^33+x^(2*N-33))*Mod(1,2);
if(poldegree(g)!=256 || !polisirreducible(g),error("irreducibility"));
if(lift(Mod(2,257)^8)!=256,error("order"));
~~~

The general problem includes binary coefficient words requiring arbitrarily many states and edits. The argument gives a positive constant on the stated class and places no uniform bound on those complexities for an arbitrary marked input.
