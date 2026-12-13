# A uniform walk exchanging binary binomial factors at every prime mark

Take a prime $p$, $n=\lfloor\log_2p\rfloor$, and $x\in\mathbb F_p^\times$ of order greater than $p^{1/3}$. Let $A_m$ consist of the nonzero subset sums of the first $m$ powers of $x$. For any growing integer prefix $m\le n$ there is a symmetric set $D\subseteq A_m/A_m$ of nonidentity directions for which the top eigenvalue of the uniform multiplicative walk on $A_n$, with zero boundary, satisfies
```math
       |D|\rho_D^2\ \ge\ m^{1+(\log4)/(\log3)-o(1)}.
```
The exponent is approximately $2.26186$. A single vector uniform on a specified set of actual binary endpoints witnesses the bound. The directions exchange equal numbers of binomial factors and apply a monomial shift. These collisions occur already for formal polynomials, so the estimate does not reach the $\exp(cn/\log n)$ scale sufficient at every slow mark. [Optimized uniform-walk criterion](which-uniform-multiplicative-walk-recovers-the-sharp-product-count.md)

## Many good subsets of a narrow range of exponents

At a width $w=m^{1-o(1)}$ choose a stride $j$ with $(w-1)j<m$ preserving equality and inequality for products of two width-$`w`$ binary polynomials. This follows from the product-stride proof with size parameter $m$ instead of $n$: the field size is at least $2^m$, the order exceeds $p^{1/3}$, and the proof gives width at least a constant times $m(\log\log(3m))^3/(\log(2m))^4$. In particular the binary polynomials on this progression all evaluate distinctly, including zero. [Product-table stride and bounds](a-prime-stride-preserving-ordinary-binary-product-tables.md)

Take $l=\lfloor(\log w-4\log\log w)/\log3\rfloor$, $N=\lfloor w/(8l)\rfloor$, and $J=[N,2N)\cap\mathbb Z$. For a finite $S\subseteq J$ set
```math
             V_S(T)=\prod_{i\in S}(1+T^i).
```
Call $S$ good if its exponent subset sums are all distinct as ordinary integers. Then $V_S$ is binary and every subset of $S$ is good. A uniform $l$-subset is good with probability $1-o(1)$. Indeed, randomly label its members as an ordered tuple sampled without replacement. For each nonzero signed coefficient vector of length $l$, reveal all its positions except one having nonzero sign. Conditional on these values, at most one of the remaining $N-l+1$ integers could make the signed sum zero. The bad probability is at most $3^l/(N-l+1)=o(1)$. The same bound works for uniform subsets of any size at most $l$.

The elements $1+T^i$ for $i\in J$ are multiplicatively independent in $\mathbb Q(T)^\times$. Indeed the cyclotomic factor $\Phi_{2i}$ divides $1+T^{i'}$ only if $i'/i$ is an odd integer, which forces $i'=i$ in this interval. The monomial $T$ is independent of those elements by its order of vanishing at zero.

## A vector and one explicit symmetric direction set

Put $L=\lfloor w/2\rfloor$ and $t=\lfloor l/2\rfloor$. As vertices of the test vector take all
```math
       (T^a V_S)(x^j),\qquad 0\le a\lt L,\quad |S|=l,\quad S\text{ good}.
```
Their degrees before the stride substitution are less than $L+2Nl<w$. The values are distinct by binary injectivity and multiplicative independence; the support $B$ is contained in $A_m$. For directions take
```math
          (T^v V_P/V_Q)(x^j),\qquad
           |v|\le L/2,\quad |P|=|Q|=t,\quad
           P,Q\subseteq J\text{ good and disjoint}.
```
Each direction is a ratio of two width-$`w`$ binary words after putting any monomial onto the appropriate side. Different triples give distinct ratios as formal functions by the cyclotomic valuations and disjointness. Comparison of two ratios only compares products of two binary words, so they remain distinct in $\mathbb F_p^\times$. None is the identity, and the set is symmetric. In particular
```math
              |D|\le (L+1)\binom Nt\binom{N-t}t .
```

To count moves retained on $B$, take $S$ uniformly from all the $l$-subsets, remove a uniformly chosen $t$-subset $Q$ of $S$, and insert a uniformly chosen $t$-subset $P$ of $J\setminus S$. The resulting $l$-subset $S'$ is again uniform. With probability $1-o(1)$ both $S$ and $S'$ are good, hence so are $Q$ and $P$. Thus averaged over good $S$ there are at least $(1-o(1))\binom lt\binom{N-l}t$ valid index exchanges. For every $|v|\le L/2$ at least $L/2$ of the $L$ shifts $a$ satisfy $0\le a+v<L$. These give directed edges between the corresponding endpoints of $B$. The normalized indicator of $B$ has Rayleigh quotient at least its mean internal directed degree divided by $|D|$, and each label is counted once at a given vertex. Consequently
```math
 |D|\rho_D^2\gg L\binom lt^2
        \frac{\binom{N-l}t^2}{\binom Nt\binom{N-t}t}
        \ge L\binom lt^2\exp(-O(l^2/N))/O(1).
```
For the last bound, each of the two numerator-to-denominator binomial ratios is at least $((N-l-t+1)/N)^t$. Since $l^2/N\to0$, the central binomial coefficient gives the claimed exponent. In particular the lower bound comes from steps that actually stay in the original endpoint set, without a hypothesis on an unknown eigenvector.
