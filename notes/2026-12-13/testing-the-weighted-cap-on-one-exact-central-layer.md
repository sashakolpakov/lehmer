# Testing the weighted cap on one exact central layer

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. The weighted question asks for a positive fraction of the $a$ positions on which the nonempty subsets summing to any given residue have total weight at most one, with weight $2^{-|S|}$ for subset $S$. It suffices to check a single layer of equal-sized subsets with prescribed integer moments. The resulting uniform positive fraction remains open.

For $a\ge4$ choose $k=2$, or take $k=k(a)\ge1$ with $Q=2^k=o(a)$. For example $k=\max(1,\lfloor(\log_2 a)/2\rfloor)$ imposes a growing number of moments. Choose $m=Qb$ positions $0\le j_0<\cdots<j_{m-1}<a$, with $b\ge1$. Let $\mathcal C_{m,k}$ consist of binary words satisfying
```math
       \sum_{i=0}^{m-1}(2e_i-1)\binom{i}{h}=0
                   \qquad (0\le h\lt k).
```
These are the **ranks within the selected list**. The residue still uses each original power $x^{j_i}$. When $k=2$ the subsets have exactly $m/2$ positions and their ranks sum to $m(m-1)/4$.

**One-layer test.** For each $y\in\mathbb F_p$, including zero, require
```math
     \#\left\{e\in\mathcal C_{m,k}:
           \sum_{i=0}^{m-1}e_i x^{j_i}=y\right\}\le 2^{m/2}.
```
Along any family of admissible inputs with $a\to\infty$, a selection of size at least $\delta a$ passing this test exists uniformly for some $\delta>0$ if and only if the original weighted question has a uniform positive fraction there. In fact every passing selection of size $m\ge\delta a$ contains a dissociated subselection of size at least $(\rho-o(1))m$, where $H_2(\rho)=1/2$ and $\rho=0.11002786\ldots$ is the smaller root. Here $H_2$ is binary entropy in bits. With $k=2$ and $m\ge512$, the subselection has more than $m/12$ positions.

## Size of the exact layer

The density $P_k(m)=2^{-m}|\mathcal C_{m,k}|$ satisfies the absolute bound
```math
  -\log_2 P_k(2^k b)
   \le E_{k,b}:=\sum_{h=1}^k 2^{k-h}
         \log_2\left(1+2\binom{2^{h-1}b}{h}\right)
   \le C 2^k\log_2(2b).
```
Indeed condition the two halves of a binary word to be centered through moment $k-2$. Their signed moments of order $k-1$ have identical symmetric conditional laws. The translation identity for binomial coefficients cancels the lower moments, so the final requirement is that these two independent moments sum to zero. Its probability is at least the reciprocal of the number of possible values by Cauchy–Schwarz. Iteration gives the displayed sum. For its last bound use $\binom{2^{h-1}b}{h}\le (2^{h-1}b)^h$ and sum the convergent series with terms $2^{-h}h$ and $2^{-h}h^2$. In particular $E_{k,b}/m\le C\log_2(2b)/b$, uniformly in $k$. This is a full interval of ranks, so every selected bit participates. [Full-interval density estimate](../../research/lehmer-mahler-measure/how-much-binary-growth-survives-prescribing-integer-moments.md#the-exact-center-at-growing-order) · [A construction on an almost full mask permitting higher orders](exact-central-moments-on-an-almost-full-set-of-binary-positions.md)

## Passing from one layer to a selection

Let $D$ be the largest number of dissociated positions in the chosen list. On the exact layer the number of distinct residues is at least $2^{m/2-E_{k,b}}$ at a passing input. The entire list has at most $\sum_{i=0}^D\binom mi$ distinct residues. To see this, take the lexicographically first binary representative of every residue. If a set of positions realizes every binary pattern among these representatives, any collision between patterns there would allow a later one to be replaced with an earlier one while preserving all other bits. Thus such a set is dissociated and Sauer's inequality applies. When $D\le m/2$,
```math
             H_2(D/m)\ge 1/2-E_{k,b}/m.
```
For $m\ge\delta a$ one has $b\ge\delta a/Q\to\infty$, proving the stated fraction. For $k=2$ the explicit loss is at most $4\log_2(m+1)$, and $1/2-4\log_2(m+1)/m>H_2(1/12)$ for $m\ge512$. A dissociated sublist passes the original cap since at most one subset represents a given value. [Shattering argument for subset sums](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md)

Conversely, from any $s$ positions passing the original cap retain the first $m=Q\lfloor s/Q\rfloor$. Removing positions preserves the cap. The omitted suffix has length less than $Q$, and every word on the exact layer has the same weight $2^{-m/2}$. Therefore the retained list passes the one-layer test. For $s\ge\delta a$ its size is at least $(\delta-o(1))a$, and every sufficiently large input in the family supplies a qualifying multiple of $Q$.

There is also a test on the entire original prefix without choosing positions. Set $m=Q\lfloor a/Q\rfloor$, take $j_i=i$, and count the distinct residues on $\mathcal C_{m,k}$. A uniform positive exponential rate in $a$ for this count is equivalent to a uniform positive dissociated fraction on the original $a$ sites. Indeed, if $D_a$ sites are dissociated then at least $D_a-(a-m)$ survive truncation. Fixing all the other bits in that prefix shows that any residue has at most $2^{m-D_a+(a-m)}$ representatives there. Consequently the central count is at least $2^{D_a-(a-m)-E_{k,b}}$. The converse follows from the shattering bound on the original full list. All errors here are $o(a)$ at the same primes and multipliers.
