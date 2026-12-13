# How long both affine copies can overlap inside a Paley graph

For an odd prime $`p`$ write $`\Phi_x(A)=xA\cup(xA+1)`$ in $`\mathbb F_p`$. The ordinary binary prefixes start at $`\{0\}`$ and satisfy $`S_{j+1}=\Phi_x(S_j)`$ and $`S_j\subset S_{j+1}`$. For $`\chi_p(-1)=1`$ let $`P_A`$ be the real symmetric matrix with entries $`\chi_p(u-v)`$ for $`u,v\in A`$, including zero on its diagonal. Its normalized signed four-cycle count is
```math
 B(A)=\mathop{\rm tr}(P_A^4)/|A|^4
      =\frac{1}{|A|^4}\sum_{u,v\in A}
                   \left(\sum_{z\in A}\chi_p((z-u)(z-v))\right)^2 .
```
The diagonal terms give $`B(A)\ge(1-1/|A|)^2/|A|`$. [The finite Paley criterion for ordinary prefixes](the-paley-operator-on-differences-inside-an-ordinary-collision.md#an-unweighted-graph-on-the-ordinary-subset-sums)

## A spectral lower bound for each ordinary growth step

For a real symmetric matrix $`P`$ put $`N(P,t)=\#\{\lambda(P)>t\}`$ counting multiplicity, and define $`d(P)=\sup_t |N(P,t)-N(-P,t)|`$. If $`A\subseteq A'`$ and $`xA+b\subseteq A'`$ for any $`b`$, with $`\chi_p(x)=-1`$, then
```math
                   d(P_A)\le |A'|-|A|.
```
Indeed $`P_A`$ and $`-P_A`$ are principal submatrices of $`P_{A'}`$ up to relabeling. At each threshold interlacing places their two counts in the same interval $`[N(P_{A'},t)-(|A'|-|A|),\,N(P_{A'},t)]`$. Consequently $`Y_j=|S_j(x)|`$ satisfies the finite inequality
```math
          Y_n\ \ge\ Y_m\prod_{j=m}^{n-1}
                         \left(1+\frac{d(P_{S_j})}{Y_j}\right).
```
The estimate below shows how little spectral imbalance the affine branches can force without their full history.

There is also a bound on every individual representation fiber. For $`A\subseteq\mathbb F_p`$, $`K=|A|`$, let $`r_s`$ count pairs in $`A^2`$ with $`a+xb=s`$, where $`\chi_p(-1)=1`$ and $`\chi_p(x)=-1`$. Then
```math
          r_s\le K-d(P_A),\qquad
          |A+xA|\ge K^2/(K-d(P_A)).
```
The map $`b\mapsto s-xb`$ matches the two coordinate projections of the fiber bijectively and reverses every edge sign. The signed matrix on the first projection is therefore a common principal restriction, up to relabeling, of $`P_A`$ and $`-P_A`$ of size $`r_s`$. Interlacing at each threshold proves the bound, and $`\sum_s r_s=K^2`$. Taking $`A=S_m(x^2)`$ gives the ordinary $`2m`$-position support.

The fiber estimate can attain equality at a high-order natural-width mark. At $`p=61`$, $`x=37`$ has order twenty. At even width four the two-site lane is $`A=(0,1,27,28)`$. Writing $`v=(1,-1,-1,1)`$ in that order gives $`P_A=I-vv^{\mathsf T}`$, with eigenvalues $`1,1,1,-3`$ and $`d(P_A)=2`$. The fiber of zero consists of $`(0,0)`$ and $`(1,28)`$, attaining $`K-d(P_A)`$.


## A slowly growing exact orbit from a larger initial set

Fix $`0<a<1/4`$ and $`\epsilon>0`$. In a dyad $`X\le p<2X`$ set $`M=2^{\lfloor a\log_2 X\rfloor}`$, $`L=\lfloor(\log_2 M)/8\rfloor`$. For all but $`O_{a,\epsilon}(X^{1-\delta})`$ of the primes $`p\equiv5\bmod8`$, with some $`\delta>0`$, there are sets $`A_0,\ldots,A_L`$ for which $`x=2`$ is a nonsquare of order greater than $`p^{1/3}`$ and the following all hold:

- $`0\in A_0`$. Every vertex of $`A_0`$ can be reached from zero by a path of the two forward arrows staying in $`A_0`$.
- $`A_k\subseteq A_{k+1}=\Phi_2(A_k)`$ for all $`0\le k<L`$. Uniformly, $`|A_0|=(1+o(1))LM/2`$, $`|A_L|\le(2+o(1))|A_0|`$, and $`|A_{k+1}|/|A_k|\le1+(2+o(1))/L`$.
- $`B(A_k)\le |A_k|^{-1+\epsilon}`$ simultaneously for all $`0\le k\le L`$.

Thus a rooted initial set of size $`p^{a+o(1)}`$ permits a window of length $`(1/8+o(1))\log_2|A_0|`$ with small affine boundaries and signed four-cycle counts near their diagonal scale. Every nonempty initial set at $`x=2`$ has $`|\Phi_2^k(A_0)|\ge 2^k`$ for $`2^k\le p`$, by following all words from a single point. A window with support remaining within a fixed factor of its initial size can therefore have at most $`\log_2 |A_0|+O(1)`$ steps in this example. The ordinary sets from $`\{0\}`$ at the same multiplier have $`|S_j(2)|=2^j`$ throughout the natural width.

### Dyadic layers

Work first over $`\mathbb Q`$. Put $`q=2^{2L}`$ and $`M=q2^T`$. Take the set $`D`$ of reduced fractions $`b/2^j`$ with odd $`1\le b<M`$ and $`L<j\le2L`$. Its size is $`LM/2`$. Define $`C_k=\bigcup_{i=0}^k\Phi_2^i(D)`$ for $`0\le k\le L`$. In the layer with reduced denominator $`2^r`$, its odd numerators are all integers of that parity from one up to $`M-1+(2^i-1)2^r`$, where $`i=\min(k,2L-r)`$ and $`L+1-k\le r\le2L`$. This follows from $`\Phi_2^i(D)=2^iD+\{0,\ldots,2^i-1\}`$. The translated odd intervals meet or abut because $`2^r\le M`$. Summing gives
```math
 |C_k|=\frac{LM+k(M+q)}2-2^L+2^{L-k}.
```
In particular each step adds at most $`(M+q)/2`$ new vertices.

To make the two-branch forward sets nested, complete the predecessors of the top layer. Put $`R_q=\{1,3,\ldots,q-1\}`$ and
```math
 E_t=\{h+r/(q2^t):0\le h<2^{T-t},\quad r\in R_q\},
 \qquad 0\le t\le T.
```
Here $`h`$ is integral. Then $`E_0`$ is the top denominator layer of $`D`$ and $`\Phi_2(E_t)=E_{t-1}`$ for $`1\le t\le T`$. The union $`E`$ of the $`E_t`$ with $`1\le t\le T`$ has fewer than $`M/2`$ vertices. At each prime reduce all these dyadic rationals. For the $`q/2`$ residues of $`E_T`$ take their least nonnegative integer representatives and adjoin every integer prefix of their binary expansions, including zero. Denote the set of these prefix vertices by $`R`$. Now define $`A_0=D\cup E\cup R`$ and $`A_k=\Phi_2^k(A_0)`$. Each path to a point of $`E_T`$ stays in $`R`$. From $`E_T`$ all of $`E`$ and $`E_0`$ are reachable by their defining recursions. From $`E_0`$ successive doublings reach all lower layers of $`D`$. Zero is fixed by one arrow. Therefore $`A_0\subseteq\Phi_2(A_0)`$ and the iterates are nested.

The native parts $`H_k=C_k\cup E`$ reduce injectively. Multiplying every point by $`M`$ gives nonnegative integers at most $`2M^2`$, less than $`p`$ for large $`X`$. The sets $`A_k`$ contain $`H_k`$ by nesting, and
```math
 A_k\setminus H_k\subseteq\Phi_2^k(R),\qquad
 |\Phi_2^k(R)|\le 2^k q(2+\log_2 p)=M^{3/8+o(1)}.
```
Indeed every $`k`$-step image of a point of $`E`$ lies in $`E`$ or belongs to an iterate of $`E_0`$ within $`C_k`$. Also $`|E|\le M/2`$ and $`q=o(M)`$. These bounds on $`H_k`$, $`R`$ and the increments of $`C_k`$ prove the size and overlap estimates. The primes in the dyad with $`\mathop{\rm ord}_p(2)\le p^{1/3}`$ divide the product of $`2^i-1`$ over $`i\le(2X)^{1/3}`$. Their number is $`O(X^{2/3}/\log X)`$. The quadratic supplement gives $`\chi_p(2)=-1`$ for $`p\equiv5\bmod8`$.

### Fourth moments on the whole orbit

Write $`K=|H_k|`$. The integer set $`MH_k`$ lies in $`[0,2M^2]`$ and has the same fourth moment after reduction as $`H_k`$. Fix distinct endpoints $`u,v`$ in this integer set. For each nonzero rational squareclass there are $`M^{o(1)}`$ choices of $`z`$ with $`(z-u)(z-v)`$ in that class, uniformly in $`k,u,v`$. Here is the Pell count. Both algebraic integers $`s_\pm=2z-u-v\pm 2\sqrt{(z-u)(z-v)}`$ belong to a common field of degree at most two for a fixed class. They satisfy $`s_+s_-=(u-v)^2\ne0`$. The number of ideal divisors of $`((u-v)^2)`$ there is at most $`\tau(|u-v|^4)^2=M^{o(1)}`$ by the integer divisor bound. Each ideal admits $`O(\log M)`$ generators of this shape: all conjugate absolute values lie between $`M^{-O(1)}`$ and $`M^{O(1)}`$, and modulo torsion any real quadratic unit above one has size at least the golden ratio, by its norm and trace. The imaginary quadratic case has at most six units. Finally $`s_+`$ recovers $`z`$ by adding $`(u-v)^2/s_+`$. [Two-edge count in general degree](the-paley-operator-on-differences-inside-an-ordinary-collision.md#two-edges-and-a-pell-equation)

For primes $`p\equiv5\bmod8`$, group the nonzero products by their positive odd squarefree parts. This merges at most four rational squareclasses. The factors from the sign and from $`2`$ are constant in $`p`$ for each class. The resulting signed coefficient masses for uniform $`z`$ have squared sum at most $`M^{o(1)}/K`$. Products have size at most $`4M^4<X`$ eventually. Heath-Brown's inequality for quadratic characters bounds the sum over these dyadic primes of the squared inner character mean by $`O_{a,\eta}(X^{1+\eta}/K)`$ for any $`\eta>0`$. Indeed the two large sieve parameters are $`O(X)`$ and $`O(M^4)`$, and splitting the latter range dyadically costs a subpower factor. Reciprocity introduces no sign since $`p\equiv1\bmod4`$. Coincident endpoints carry weight $`1/K`$. Averaging over the endpoints proves the same bound for the sum of $`B(H_k)`$. Since $`K=X^{a+o(1)}`$, Markov's inequality gives $`B(H_k)\le K^{-1+\epsilon/2}`$ outside $`O_{a,\epsilon}(X^{1-\delta})`$ exceptions simultaneously over the $`L+1`$ indices, after reducing $`\delta`$ if necessary. [Rational quadratic large sieve, equation (1.1)](https://arxiv.org/pdf/1112.1642)

For $`K'=|A_k|`$ extend the signed matrix of $`H_k`$ by zero to all of $`A_k`$. The difference after normalizing both matrices by $`K'`$ is supported on at most $`2K'(K'-K)`$ entries, each of magnitude at most $`1/K'`$. Its Schatten four-norm is bounded by its Frobenius norm, at most $`\sqrt{2(K'-K)/K'}`$. This is $`O(K^{-5/16+o(1)})`$ by the bound on the path vertices. The triangle inequality gives
```math
 B(A_k)^{1/4}\le B(H_k)^{1/4}+\sqrt{2(K'-K)/K'} .
```
This proves the claimed moment bound for large $`X`$. Since $`\log |A_k|/\lfloor\log_2 p\rfloor\to a\log 2`$ uniformly in the window, one can also use any prescribed positive continuous tolerance evaluated at this rate, by fixing $`\epsilon`$ below its minimum near $`a\log2`$. The missing uniform lower bound for the ordinary prefix problem concerns the trajectory initialized at the single point zero. [Finite checks](verify_slow_paley_affine_windows.py)
