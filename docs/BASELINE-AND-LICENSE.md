# Referência acadêmica, equivalência e licença

**Referência:** Bavaresco et al., *Simulating the quantum switch with quantum circuits is computationally hard* (Nature Communications 2025) — https://www.nature.com/articles/s41467-025-64996-6.

**Código:** https://github.com/mtcq/switch_simulation; pasta `SDP`, módulo `linkFAST.m`, sob GPL-3.0.

## O que foi verificado

A descrição pública do módulo MATLAB define, para um estado A e uma Choi B (entrada primeiro), o produto:

\[
A*B=\operatorname{Tr}_{\mathrm{in}}[(A^{\mathsf T}\otimes I)B].
\]

A implementação `apply_choi` usa essa identidade matemática. A composição serial de canais é testada contra dois métodos independentes escritos aqui: contração direta de índices e transposição parcial sobre a porta compartilhada.

## O que **não** foi verificado

Não executamos `linkFAST.m` sob MATLAB ou Octave e **não** validamos uma transcrição de suas permutações internas ou dos exemplos de quatro slots. Esse arquivo acadêmico fornece, segundo sua documentação, um caso de **estado ligado a um canal**, e não é um simulador QC-CC universal pronto.

## GPL-3.0 e propriedade intelectual

O código científico deste pacote foi escrito independentemente; **não copia nem redistribui** o código MATLAB sob GPL-3.0. Leitura de artigos, fórmulas e métodos é distinta de incorporar código licenciado. Antes de reutilizar fontes GPL, revisar compatibilidade da licença do futuro projeto. A licença de distribuição do novo projeto **ainda não foi decidida**.

O commit exato de referência permanece sem pinagem; tarefa S0-P0-09/S0-P0-10 pendente.

**QC-CC:** Wechs, Dourdent, Abbott, Branciard (2021), PRX Quantum 2, 030335, https://doi.org/10.1103/PRXQuantum.2.030335. Caracterização por históricos (Proposição 5) é a referência normativa, não implementada no pacote atual.
