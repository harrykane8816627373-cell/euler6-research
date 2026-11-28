# Complementary pairs in a four-term sixth-power residual

Working paper source, round four

Fix the unique odd summand $a$ and the right-hand base $f$ in the five-summand equation. The other four bases are even. Put $R=f^6-a^6$. The complete integral-local test for four sixth powers uses only the primes $2,3,7,13,31$, and the condition at 13 is automatic for a difference of two sixth powers. In particular $v_{31}(R)$ is a multiple of six. The proof combines the residue table at primes below 421 with an affine point argument on a smooth plane sextic over larger residue fields. See [the criterion and exact certificate](../descent/four_sixth_local.md).

For an odd prime $q\equiv3\bmod4$, write $m$ for the minimum valuation of the four even bases. If $v_q(R)>6m$, at least three of the rescaled bases are units. No two of their sixth powers can sum to zero. Thus each pair sum is a unit after removing $q^{6m}$, and two complementary pair sums are negatives of one another modulo $q$. In particular

$$
\left(\frac{\operatorname{sf}(b_i^6+b_j^6)\operatorname{sf}(b_k^6+b_l^6)}q\right)=-1
$$

for each of the three matchings. Necessarily the product of the six squarefree parts is nonsquare. This applies whenever $v_q(R)$ is not a multiple of six.

With $F=f/(f,a)$ and $A=a/(f,a)$, one of $F^2+FA+A^2$ and $F^2-FA+A^2$ is $3\bmod4$. If the unique odd summand is divisible by 3, neither quadratic factor is divisible by 3. Thus some prime $q\equiv7\bmod12$ has odd valuation in $R$. Two distinct primes are forced when $a$ is a 3-adic unit and the signs specified by $F/A$ modulo 4 and 3 disagree. The local table excludes 7 and 31 for these triggers. See [the proof, unit-count table and exceptional shapes](../descent/complementary_pair_characters.md).

There are fixed parameters passing the full integral-local test for which all prime valuations of $R$ at primes $3\bmod4$ are multiples of six. The present criterion does not decide the global equation.
