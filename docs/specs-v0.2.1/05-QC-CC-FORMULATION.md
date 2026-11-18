# Quantum Causality Lab — Formulação QC-CC de quatro slots

**ID:** QCL-QCCC-005  
**Versão:** 0.2.1  
**Estado:** **contrato estrutural e derivação pendente**, não uma implementação nem transcrição validada da Proposição 5.  
**Fonte normativa:** Wechs, Dourdent, Abbott & Branciard (2021), *PRX Quantum* 2, 030335, **Proposição 5** e equações relacionadas. DOI: https://doi.org/10.1103/PRXQuantum.2.030335.  
**Escopo:** quatro utilizações de canais de qubit com rótulos de slots `A1`, `A2`, `B1`, `B2`, sendo `A1=A2=A` e `B1=B2=B` **somente na inserção das caixas-pretas**, nunca na enumeração de slots.

## 1. O problema e os espaços

Seja `S={A1,A2,B1,B2}`. Cada slot tem entrada `I_k≈C²` e saída `O_k≈C²`. Há sistemas globais `P≈C²⊗C²` e `F≈C²⊗C²`, correspondentes a controle e alvo na entrada e na saída. Adotar a convenção `in⊗out` e Choi não normalizada de [MATHEMATICAL-CONVENTIONS.md](MATHEMATICAL-CONVENTIONS.md).

**(QC-01)** Históricos etiquetados de comprimento `j`:

\[
H_j=\{(k_1,\dots,k_j): k_a\in S,\ k_a\neq k_b\;\text{se}\;a\neq b\},\quad 0\le j\le4.
\]

Cardinalidades: `1,4,12,24,24`, total `65`. Se se esquecem os índices `1/2` de cada caixa, os prefixos de **tipos** são `1,2,4,6,6`, total `19`. O segundo conjunto é quociente combinatório, não necessariamente um conjunto de blocos PSD equivalentes. A redução por simetria exige demonstração.

## 2. Estrutura primal por históricos (contrato esquemático)

**(QC-02)** Para cada histórico não vazio `h∈H_j`, introduzir operadores hermitianos subnormalizados `W_h` nos espaços apropriados definidos pela Proposição 5; para históricos terminais incluir os sistemas externos finais. Os espaços exatos e sua ordem deverão ser transcritos da fonte antes de implementação.

**(QC-03)** Positividade por histórico:

\[
W_h\succeq0\qquad\text{para todo bloco físico de histórico }h.
\]

**(QC-04)** Restrições de fluxo causal e normalização, representadas por uma aplicação **linear**:

\[
\mathcal N_{\mathrm{QC\!\mbox{-}\!CC},4}(\{W_h\})=b_{\rm causal}.
\]

`N` não é um operador arbitrário a ser inventado: suas linhas serão explicitamente construídas a partir das identidades de traço parcial e somas sobre próximas escolhas de laboratório da **Proposição 5**. **Pendência bloqueante QC-BLOCK-01:** inserir nesta seção as equações de fonte numeradas, com domínios/codomínios, permutações de tensores e casos `j=0,1,2,3,4`. **Esta v0.2.1 não finge que a transcrição foi completada.**

**(QC-05)** Ligação das consultas a uma estratégia definida por esses blocos:

\[
\mathcal L_{U,V}(\{W_h\})=\sum_{h\in H_4}\mathcal L_h\bigl(W_h;J_{A}^{\otimes2},J_B^{\otimes2}\bigr).
\]

A igualdade é **esquemática**: o sistema de contração depende das definições reais dos blocos terminais e de sua composição. Uma implementação **não** poderá utilizar esta fórmula sem passar QC-BLOCK-01 e fixtures menores.

**(QC-06)** Teste universal exato, usando 35 rotações selecionadas por canal:

\[
\mathcal L_{U_i,V_j}(\{W_h\})=J_{\mathcal S(A_i,B_j)}\qquad (i,j)\in\{1,\dots,35\}^2.
\]

Uma única família de blocos `{W_h}` vale para todos os pares; os pesos, operações e históricos podem depender de \\(\eta,\lambda\\) conhecidos, mas nunca de `U_i,V_j`. A base completa implica igualdade universal **exata** e não automaticamente uma cota de erro aproximado.

## 3. Primal-dual e verificação independente

**(QC-07)** Após vetorização e expansão das restrições reais/complexas em um sistema real equivalente, escrever:

\[
\mathcal A(X)=b,\qquad X=(W_h)_h\in K:=\prod_h\mathbb S_+^{d_h}.
\]

As dimensões `d_h` são as do modelo *efetivamente* instanciado, não uma contagem deduzida apenas dos 19 prefixos de tipos.

**(QC-08)** Certificado dual suficiente de inviabilidade:

\[
\boxed{\quad \mathcal A^*(y)\in K^*,\qquad \langle b,y\rangle<0\quad}
\]

Na parametrização pelo produto de PSDs, isso exige **uma matriz de folga PSD por bloco**:

\[
\bigl[\mathcal A^*(y)\bigr]_h\succeq0\qquad\forall h.
\]

O vetor `y` inclui **todos** os multiplicadores de igualdades: conservação de fluxo entre históricos, normalização inicial/final, identificação de entradas e testes simultâneos. Não basta verificar `W≥0` para uma matriz testemunha global sem esses multiplicadores.

**(QC-09)** Margem verificada:

\[
\langle b,y\rangle\le -\gamma,\qquad\gamma>0,
\]

com a positividade semidefinida e as equações calculadas em aritmética exata ou intervalar com limites explícitos de arredondamento. `solver_status=INFEASIBLE` **não** conclui a prova sem QC-08/QC-09 verificados.

## 4. Testes de multilinearidade e diagonal

**(QC-10)** Antes de repetir caixas-pretas, a aplicação dos quatro slots é multilinear: para cada slot independentemente,

\[
\mathcal L(\ldots,aJ_0+bJ_1,\ldots)=a\mathcal L(\ldots,J_0,\ldots)+b\mathcal L(\ldots,J_1,\ldots).
\]

Usar operadores hermitianos de teste além de Choi CPTP, porque a propriedade é algébrica. Depois testar explicitamente a substituição `A1=A2=A`, `B1=B2=B` e a contração quadrática em cada canal. **Não** impor linearidade na variável diagonal `J_A`.

## 5. Comparações e bloqueios de prontidão

- **QC-BLOCK-01 (P0):** transcrever, numerar e checar linha a linha as restrições da **Proposição 5** para `N=4`, com todas as permutações de rótulos e a normalização de Choi escolhida.
- **QC-BLOCK-02 (P0):** construir fixtures pequenas de `N=2,3`, verificando positividade, normalização e equivalência com FO/MIX em casos trivialmente realizáveis.
- **QC-BLOCK-03 (P0):** inventariar `d_h`, número real de variáveis, linhas de igualdades, memória de canonicalização, estimativa de solver e um benchmark pequeno.
- **QC-BLOCK-04 (P0):** validar adjunto `A*`, residual dual de cada histórico e margem independente num problema conhecido viável e outro inviável.
- **QC-BLOCK-05 (Sprint 2):** fixar `basis-selection.json`, sua ordem canônica e SHA-256 **real**; recusar resultados finais sem essa seleção.
- **QC-BLOCK-06:** só após QC-BLOCK-01 a 05, abrir o problema QC-CC completo QCS-01. Uma condição `UNKNOWN` permanecerá inconclusiva.

## 6. Referências e cautelas

- [Wechs et al. (2021)](https://doi.org/10.1103/PRXQuantum.2.030335), **Proposição 5 (QC-CC)**; erratum de 2023 afeta **QC-QC**, não justifica alterar QC-CC.
- [Bavaresco & Quintino, código](https://github.com/mtcq/switch_simulation), baseline MATLAB; exemplos têm escopos restritos e não implementam diretamente QCS-01 com controle e alvo preservados.
- O próprio artigo de Wechs usa laboratórios etiquetados. A identificação de operações repetidas deve ocorrer apenas ao inserir os mesmos Choi nos slots após verificar a estrutura do processo.

**Status:** nenhum SDP completo de QC-CC ou certificado QCS-01 foi executado ou validado por este documento.
