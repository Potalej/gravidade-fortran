# LOG.md - Diário de Desenvolvimento

## [2026-12-20] v1.8.0: Adições e correções

- Adicionado o método de forças no arquivo `info.txt`.
- Melhorias no README.
- Medidas de anisotropia no módulo de estatísticas.

---

## [2026-12-17] v1.7.9: Adições

- Adicionado o método de Lambert-Watson de ordem 6;
- Adicionados mais raios lagrangianos em `estatisticas.f90`;
- Otimizações na rotina de raios lagrangianos em `utilidades.f90`.
- Adicionado o Plummer girante no gerador de valores iniciais.

---

## [2026-11-26] v1.7.8: Correção

- Correção para manter a coerência quando um método multipasso for usar um método hierárquico e o parâmetro `massas_iguais` for `True`.

---

## [2026-11-19] v1.7.7: Correções + LW4SIM

- **CORREÇÃO**: A árvore e os perfis de densidade não estavam usando o módulo `tipos`, então para `DPRECISAO=128` o programa não estava compilando (agora compila, mas não funciona. Preciso descobrir a razão);
- **CORREÇÃO**: Os métodos multipasso lineares estavam sendo inicializados com a opção `massas_iguais:False` mesmo quando era `True`. Isso implicava numa diferença significativa nas forças, o que gerava erros. Isso foi corrigido.
- Implementado o método de Lambert-Watson de 4ª Ordem Simétrico (`lw4sim`), que é um multipasso linear.

---

## [2026-11-19] v1.7.6: Correção

- Havia um erro na versão paralelizada do Dehnen que introduzia lixo sobre as forças. Corrigido.
- Também aumentado o número máximo de nós para a árvore quando $N < 1000$. Deixei $10N$ apenas porque deu certo, não tenho estimativas ainda.

---

## [2026-11-18] v1.7.5: Dehnen paralelo

- A parte que mais demora no método de Dehnen é o `mutual_interaction_walk`. Armazenando as listas de interação mútua até uma certa quantidade, conseguimos rodar as interações paralelamente.
- Isso dá alguns problemas quando N é grande porque o `REDUCTION` cria várias cópias, então consome memória e eventualmente não funciona. Mas para N relativamente pequeno funciona bem, melhor que o sequencial.

---

## [2026-11-17] v1.7.4: Perfis de densidade

- Incorporados os perfis de densidade desenvolvidos no repositório `hierarquicos`. Agora é possível gerar valores iniciais com Plummer, Hernquist ou Homogeneous (ou `nenhum`, usar o antigo).
- Também é possível definir a `seed` para gerar. Se passar `-1` não é usada nenhuma (pré-definida).
- O condicionamento não está ligado com o perfil de densidade, sendo possível sortear valores com um perfil e depois condicioná-los ainda assim. Para não condicionar, é só passar `modo: sorteio`.

---

## [2026-11-09] v1.7.3: Correção nos métodos multipasso lineares

- Os métodos multipasso lineares não estavam funcionando com árvores e com a opção `massas_iguais:true`. Agora o método auxiliar utiliza `massas_iguais:false` se a árvore for utilizada pelo principal, e também usa as forças diretas em vez da árvore.

---

## [2026-11-03] v1.7.2: Método de Barnes-Hut otimizado

- Implementada a versão de grupos do método de Barnes e Hut (Barnes, 1990).

---

## [2026-10-19] v1.7.1: Método de Dehnen-Marcello e melhorias

- Implementada a correção de Marcello, que utiliza octupolos no método de Dehnen para anular o torque e conservar momento angular total.
- Alguns vetores da árvore também foram alterados de modo a explorar a ordenação padrão do Fortran.
- Melhorias nos prints de saída da simulação.
- Algumas funções do módulo de utilidades foram paralelizadas.

---

## [2026-09-20] v1.7.0: Árvore e método de Dehnen

- Finalmente a árvore foi sincronizada com o `hierarquicos`. Agora sim.
- Implementado o algoritmo de Dehnen, que utiliza a árvore para calcular interações célula-célula e repassar para as partículas. É parecido com o Barnes-Hut mas envolve ideias do FMM, embora não o seja também. Conserva momento linear total, e conserva o angular total se usar só monopolo.

---

## [2026-09-20] v1.6.0: Multipolos

- Adicionado o uso da expansão multipolo no método de Barnes-Hut, que é usado através do parâmetro `tree_multipole` que pode ser 1 (monopolo), 4 (quadrupolo) e 8 (octupolo). Está sincronizado com a última atualização do repositório `hierarquicos`, de mesma data.

---

## [2026-09-17] v1.5.3: Correções nas colisões

- O critério < dq, dp > estava errado, faltava dividir pelas massas. No caso de massas iguais não faz diferença, mas para massas diferentes pode fazer.
- Melhorada a implementação de detecção de colisões usando a octree, funcionando mesmo quando as forças são calculadas diretamente.

---

## [2026-09-13] v1.5.2: Pequenas correções e Verlet DKD

- Correções pontuais na estatística e na leitura de binários.
- Verlet DKD (Drift-Kick-Drift), para poder comparar com o Rebound.

---

## [2026-09-13] v1.5.1: Estatísticas

- Gerador de estatísticas! Para usar, 
```
./gravidade -d caminho/data.extensao
```
- Leitor também em `pyutils`.
- Adicionado o amortecedor no cabecalho dos arquivos csv e bin.

---

## [2026-09-13] v1.5.0: Removendo submodules

- Apesar de ser legal e modularizado, os git submodules davam um certo trabalho a mais que estava mais atrapalhando do que ajudando. Em outro caso, em outro momento, eu faço isso de novo mas direito.

---

## [2026-09-13] v1.4.2: Validação de parâmetros

- Para garantir que todos os parâmetros necessários para geração de valores iniciais e para a simulação numérica sejam passados, adicionei um validador em cada tipo de simulador.

---

## [2026-07-10] v1.4.1: Refatoração do cálculo de forcas_par na versão paralela (CPU) (PR #20 de jGp34)

- A versão paralela de forcas_par calculava N^2 interações em vez de N(N-1)/2, pois usar a 3a Lei de Newton (Fab = -Fba) em paralelo causava uma race condition ao escrever em forcas(b,:) — o CHANGELOG (v0.2.1) confirma que isso foi uma escolha deliberada para contornar esse bug. Esta PR resolve a race condition com REDUCTION(+:forcas).

---

## [2026-06-03] v1.4.0: Testes!

- Implementação de testes para validar a execução do programa. Por enquanto constam apenas 2: um que garante que todos os métodos são chamados e outro que verifica a (ordem de) convergência dos métodos. A ideia é ir implementando mais depois.
- Rotina de cabeçalho passada para o gerenciador de versão.

---

## [2026-06-02] v1.3.2: Correções e melhorias

- Correção no uso de Barnes-Hut com massas iguais.
- Incorporação do erro nos momentos linear e angular e no centro de massas do sistema na saída (print).
- Remoção da variável incoerente "região" para o sorteio de massas.

---

## [2026-05-26] v1.3.1: Correções e melhorias

- Melhor (?) implementação da octree e do cálculo de forças usando o Barnes-Hut.
- Remoção da antiga octree em prol da nova na detecção de colisões.
- Variável "global" (no contexto das classes de simulação e integração) de octree, compartilhada entre o cálculo de forças e detecção de colisões.

---

## [2026-05-20] v1.3.0: Barnes-Hut!

- Implementação de uma árvore octree mais eficiente que a anterior, mas por enquanto usada apenas no cálculo das forças. A octree está em inglês por vir de outro projeto em que estou trabalhando, mas não faz diferença.
- Implementação do critério de Barnes-Hut para o cálculo das forças utilizando essa octree.
- Correção importante no integrador simplético Ruth4 com o uso de massas iguais.

---

## [2026-03-26] v1.2.2: Correção na escrita de caracteres

Melhoria na escrita de arquivos .csv.

---

## [2026-03-26] v1.2.1: Detecção de colisão na inicialização

Detecta colisões nos valores iniciais. Se houver, impede que a simulação seja feita e dá um aviso informando.

---

## [2026-03-26] v1.2.0: Mais métodos simpléticos!

- Implementados os métodos de Euler Compostos:
  - ecp4s5 (McLachlan, 1995): 4a ordem, 5 estágios.
  - ecp4s6 (Blanes & Moan, 2002): 4a ordem, 6 estágios.
- Implementados os métodos de Stormer-Verlet Compostos:
  - svcp6s9 (Kahan & Li, 1997): 6a ordem, 9 estágios.
  - svcp8s17: 8a ordem, 17 estágios.
- Alteração na implementação do Ruth4. Funciona da mesma forma, mas foi re-implementado numa ordem ligeiramente melhor para diminuir o erro local e alcançar precisão maior.
- Melhorias nos coeficientes dos métodos de Runge-Kutta-Nystrom.

---

## [2026-01-29] v1.1.0: Métodos multipasso! (issue #7)

- Otimização no cálculo da distâncias na colisões (utilizando a definição escalar, válida somente para R3!)
- Implementados os métodos de passo múltiplo explícitos e lineares de Adam-Bashforth de ordens 2, 3, 4 e 5.
- Esses métodos não funcionam com colisões elásticas, pois elas criam descontinuidades!

---

## [2026-01-20] v1.0.3: Removendo o vetorzão de distâncias

- O vetorzão de tamanho N * (N-1) / 2 adicionado na versão v0.4.6 só consumia memória e pouco tinha efeito prático positivo nas simulações. Sendo assim, foi removido.

---

## [2026-01-20] v1.0.2: Correção nas colisões

- O paralelismo nas colisões no geral é mais lento e ainda por cima problemático, podendo ter sobreescrevimento de valores e tudo mais. Melhor tirar!

---

## [2026-01-19] v1.0.1: Otimizações e correções

- CMakeLists.txt corrigido para compilar JSON-Fortran com REAL128 corretamente;
- Os integradores agora definem SUBROUTINES metodo e metodo_mi em vez de FUNCTIONS;
- As forças agora são computadas em operações escalares em vez de vetoriais. Isso trouxe melhora significativa de performance;
- Correções de warnings apontados pelo GPROF;
- Icônica frase de srta ros!

---

## [2026-01-12] v1.0.0!

- README.md e helper do programa melhor documentados;
- Biblioteca JSON-Fortran sendo importada via pacotes por padrão, e podendo ser compilada localmente se desejado ou se necessário (com -DPRECISAO diferente de 64).
- Identidade visual (kkkk).
- Tudo funcionando (aparentemente)!

---

## [2025-12-22] v0.9.5: Bibliotecas externas com git submodules

Git modules é uma ferramenta bem útil, aparentemente. Melhor que o jeito estranho que eu tinha feito na v0.9.3. O importante é que está funcionando e só precisa de internet uma vez! A menos, claro, que algo mude no utilidades ou no valores-iniciais.

---

## [2025-12-18] v0.9.4: Melhorias no CMakeLists.txt

Fiz algumas mudanças no conteudo que é exibido na tela pelo CMakeLists. Ficou mais organizado e legivel.
Também concertei a detecção do Python, que agora olha primeiro para o ambiente virtual se for o caso (como o conda) e depois para a máquina.

---

## [2025-12-17] v0.9.3: Bibliotecas externas e uso offline

Para quando for necessário rodar o programa offline, as bibliotecas de utilidades e de valores iniciais serão baixadas automaticamente uma única vez e depois sua versão local será utilizada. Para forçar a atualização, basta apagar as pastas em libs/ ou então usar a flag:
```
cmake -B build -DFORCAR_ATUALIZAR_REPO=ON
```
que a versão mais atualizada será baixada.

---

## [2025-12-17] v0.9.2: repos.cmake

Só para facilitar um pouco a manutenção dessas coisas.

---

## [2025-12-17] v0.9.1: Adaptação para rotina do valores-iniciais

Fiz uma modificação na biblioteca de valores iniciais, então precisei fazer uma pequena alteração no gravidade-fortran.

---

## [2025-12-16] v0.9.0: Independência de bibliotecas `utilidade` e `valores-iniciais`

O processo de geração de valores iniciais merecia ser algo separado do gravidade-fortran, e de fato já havia tido uma situação em que um colega queria apenas gerar os valores iniciais para rodar em seu próprio programa, mas não queria ter que instalar todo o gravidade-fortran. Agora, então, é possível compilar a biblioteca `valores-iniciais` separadamente, disponível no repositório:
> https://github.com/potalej/valores-iniciais
Como consequência, precisei separar a biblioteca de `utilidades` também, disponível no repositório:
> https://github.com/potalej/utilidades
Isso será útil para as análises. De toda forma, tudo segue funcionando normalmente, a diferença é que as duas bibliotecas agora são baixadas do repositório pelo CMake.

---

## [2025-11-11] v0.8.2: Opção de arquivo de saída (issue #14)

Agora é possível escolher o tipo de arquivo de saída através do parâmetro `-es .tipo` ou `--extensao-saida .tipo`.

---

## [2025-11-10] v0.8.1: Opção de pasta de saída (issue #15)

Agora é possível escolher a pasta de "out". Basta passar o parâmetro `-ps destino` ou `--pasta-saida destino`.

---

## [2025-10-14] v0.8.0: Nova forma de armazenar dados

Após sugestão, troquei o uso de arquivos CSV por arquivos binários na saída de dados. Isso traz uma redução considerável no tamanho dos arquivos de saída, bem como tem um impacto positivo significativo em simulações com muitos salvamentos.

---

## [2025-08-13] v0.7.2: Correção na inicialização da simulação

Na modularização não adicionei as variáveis que guardam se as massas são iguais, o que impacta no output de informações da simulação.

---

## [2025-08-11] v0.7.1: Enviando o tempo na exibição

Para facilitar comparações, o instante $t$ agora é enviado pelo socket quando o "exibir" estiver habilitado.

---

## [2025-08-08] v0.7.0: Maior modularização do programa

- Boa parte do programa foi refatorada e reorganizada para tudo ficar mais modularizado. Isso incluiu mudanças no CMakeLists principal e na criação de um secundário para os integradores.
- Alguns módulos foram transformados em bibliotecas, o que aumenta a centralização e ao mesmo tempo reduz a dependência entre módulos, o que permite testar melhor e futuramente fazer alterações sem tanta dificuldade.
- O integrador-base dos métodos de Runge-Kutta também foi suprimido e os métodos de Runge-Kutta disponíveis (de passo fixo) foram adaptados para a estrutura comum de integração.
- Agora adicionar integradores ficou mais fácil:
  - Adicione o integrador em algum subdiretório de "src/calcs/integracao";
  - Adicione a referência em "src/calcs/integracao/CMakeLists.txt".

---


## [2025-08-03] v0.6.2: Correções e melhorias

- "src/libs/aleatorio.f90": Para a geração de valores iniciais, agora o "raio" não é mais um parâmetro, sendo calculado em função do intervalo passado. Além disso, se o intervalo não for simétrico na origem, os valores gerados também não serão, com a devida translação.
- "src/calcs/mecanica/colisao.f90": Não é necessário calcular a norma do vetor normal, apenas o seu quadrado, então isso foi removido.
- "src/calcs/condicionamento/condicoesIniciais.f90": Código adaptado para o módulo "aleatorio", e também adiciona a opção `sorteio`, que não condiciona os valores iniciais, simplesmente os gera.
- "src/calcs/condicionamento/condicionamento.f90": Adaptação para o módulo "aleatorio", melhorias no processo de condicionamento direto, inclusão de condições de Sundman e de Delta.

---

## [2025-07-26] v0.6.1: Mais sobre o potencial amortecido e o virial

Na v0.5.5 corrigi a geração de valores iniciais no sentido de usar o potencial amortecido quando necessário. Ocorre que o cálculo do virial estava incorreto, porque o potencial deixa de ser homogêneo, então a expressão correta para o virial é:

$$
\dfrac{dG}{dt} = 2T + \sum_{a=1}^N \langle \vec F_a(\vec q), \vec q_a \rangle
$$

Para mais detalhes, [veja a wikipedia](https://en.m.wikipedia.org/wiki/Virial_theorem#Statement_and_derivation).

Isso também me obrigou a mudar o condicionamento do Aarseth, já que o interesse principal é no equilíbrio, e não exatamente nos valores de $T$ e $V$. Adicionei a rotina do Aarseth Modificado para fazer isso, sendo idêntico ao Aarseth no caso em que não há amortecimento.

---

## [2025-07-24] v0.6.0: GPU + N-corpos? Vamos experimentar

Adicionei um primeiro teste de uso de GPU neste programa, usando o OpenMP offloads para placas NVidia. Ainda não entendo direito como isso funciona, mas pelo menos já funciona. Com o tempo vou aprendendo e melhorando. Evidentemente, está em fase experimental. Mais para frente penso em tentar usar CUDA se parecer valer a pena. Antes, preciso aprender o básico.

Por ora, para compilar usando a GPU é só passar a flag

```shell
-DUSAR_GPU=ON
```

que só vai funcionar também para placas da NVidia.

Ah, também coloquei as funções de força numa pasta separada, finalmente.

---

## [2025-07-24] v0.5.6: Melhorias - Usando melhor o json-fortran e massas normalizadas

Quando adicionei o JSON-Fortran algumas versões atrás, o utilizei quase que somente no script de simulação, e estava passando os parâmetros manualmente para o integrador e outras rotinas. Isso não faz sentido. Simplesmente melhorei a escrita do código, o que acaba facilitando adicionar funcionalidades no futuro.

Das massas normalizadas, estava confusa a entrada de dados especialmente para sorteio de valores iniciais. Estava algo assim:

```json
"massas_iguais": true,
"sorteio":{
  "massas": {
    "intervalo": [1.0, 2.0],
    "distribuicao": "uniforme"
  }
  ...
}
```

Não era claro o que isso deveria fazer. Agora melhorei:

```json
"massas_iguais": true,
"sorteio":{
  "massas": {
    "normalizadas": false,
    "intervalo": [1.0, 2.0],
    "distribuicao": "uniforme"
  }
  ...
}
```

1. A opção `massas_iguais` se aplica somente à otimização das funções de força e dos integradores, e não depende das massas serem de fato iguais.

2. Se a opção `normalizadas` estiver ativada, as outras opções de massas serão ignoradas e as massas serão tomadas como 1/N.

3. Se estiver desativada, o intervalo será levado em conta. Se seu mínimo e seu máximo forem iguais, as massas serão iguais a esse valor e a distribuição não será levada em conta.

4. Se o intervalo tiver mínimo e máximo diferentes, a distribuição será utilizada para sortear os valores nesse intervalo.

---

## [2025-07-21] v0.5.5: Correção - Amortecimento do potencial no condicionamento

Na v0.5.4 incorporei corretamente a energia amortecida em quase todo o código, mas faltou incorporá-la de fato no processo de condicionamento de valores iniciais, pois me baseei completamente na hipótese do potencial ser homogêneo de grau -1, o que não ocorre no amortecimento. Corrigi isso no condicionamento indireto e no de Aarseth adicionando a subrotina `condicionar_potencial_amortecido`, que aplica o método de Newton para resolver o problema

$$f(h) = V_1 (hq_0) - \varepsilon (E - T),$$

e a posição condicionada final é \(h \epsilon q_0\).

O condicionamento direto depende fortemente do potencial ser homogêneo, e ao que me consta trata-se de um problema implícito tridimensional (alpha, beta, omega), o que necessita de um Newton complicado demais por agora. Assim, por enquanto, o condicionamento indireto lança um aviso quando usado com \(\varepsilon \neq 0\), indicando que não funciona, e o de Aarseth só o usa quando não há amortecimento.

---

## [2025-07-20] v0.5.4: Correção - Energia amortecida

Quando adicionamos um amortecimento na força também precisamos incluir isso no potencial, mas por algum motivo isso não estava feito na versão sincronizada, então adicionei. Agora o potencial tem um \(\varepsilon\) também!

---

## [2025-07-12] v0.5.3: Correções nos RK's, melhorias nos INTENTs e atualizações

- Por falta de uso não percebi que os Runge-Kuttas estavam com problemas. Corrigi.

- Arrumei o uso de INTENTs, que principalmente no caso dos OUTs estava definido como INOUT. Isso faz alguma diferença, provavelmente.

---

## [2025-07-12] v0.5.2: Plot em tempo real em Linux também!

Pronto, agora a atualização da v0.5.0 também funciona em Linux, hehe

---

## [2025-07-11] v0.5.1: Correções e remoção de variáveis inúteis

Ativei uma flag de depuração por curiosidade e centenas de linhas de avisos apareceram. Fiz questão de resolver a maioria deles, principalmente removendo variáveis que declarei mas não usei ou parei de usar em algum momento e esqueci lá. É isso.

---

## [2025-07-11] v0.5.0: Plotando em tempo real via sockets!

As pessoas sempre ficam curiosas sobre o que exatamente faço, e dificilmente consigo mostrar já que é chatíssimo o processo de ler os dados de uma simulação e gerar um vídeo usando Python.

Para resolver isso, implementei o valor booleano `exibir` nos dados iniciais, que quando ativado se conecta a um socket e envia dados de posição (futuramente de velocidade também) continuamente. Com o python, por exemplo, conseguimos capturar esses dados e plotá-los usando alguma biblioteca otimizada para esse tipo de coisa.

É evidente que o programa fica muito mais lento. Mas é legal para ver mais ou menos o que acontece em algum determinado instante da simulação. E as pessoas gostam de ver centenas ou milhares de bolinhas saltitando pela tela. Confesso que também gosto :)

Ah, e por enquanto só funciona no Windows. Vou resolver isso daqui uns dias.

---

## [2025-07-10] v0.4.7: Otimização significativa no cálculo da força e GPROF

- Por algum motivo, separar o cálculo da força entre dois corpos em uma outra função reduziu o tempo do RKN551 entre 30% e 50%. Inclusive, o desempenho utilizando uma `FUNCTION` é melhor que o utilizando uma `SUBROUTINE`. Vai entender...

- Para analisar o desempenho do programa incorporei o GPROF. Para habilitá-lo, basta compilar o programa utilizando a flag `-DGPROF=ON`.

---

## [2025-07-10] v0.4.6: Vetor global de distâncias

As distâncias entre os corpos são utilizadas em pelo menos quatro locais diferentes: na integração, nos choques elásticos, na correção e no cálculo do potencial, geralmente nessa ordem. Assim, o módulo `integracao` agora tem um vetor de distâncias que é atualizado durante o cálculo das forças (na integração) e é utilizado pelas outras funções. Isso reduz consideravelmente o custo das outras operações, que são todas \(N(N-1)/2\) a princípio.

---

## [2025-06-09] v0.4.5: Agora a flag PRECISAO também se aplica ao JSON-Fortran

O problema mencionado nas versão 0.4.0 e corrigido com certa tramóia na versão 0.4.2 sobre o JSON-Fortran por padrão vir instalado no sistema em REAL64 agora foi corrigido completamente. A flag PRECISAO (que pode ser utilizada na compilação como `-DPRECISAO=X`) agora também se aplica ao JSON-Fortran, o que permite utilizar precisão dupla ou quádrupla (acho que simples também) sem problemas.

---

## [2025-06-09] v0.4.4: Não é muito inteligente não manter uma versão local de uma biblioteca

Baixei a versão 9.0.3 (fevereiro/2025) do JSON-Fortran e a coloquei localmente para ser compilada junto do resto do programa. Não era possível usá-la na Rede IME por ser necessário instalá-la como pacote, e assim também faz mais sentido. Tudo certo.

---

## [2025-06-03] v.0.4.3: Maiores cuidados com os coeficientes de integração e implementação do Apêndice A de (FUKUSHIMA,2000)

- Coeficientes definidos em 128 bits para garantir a máxima precisão dos métodos com ordem maior que 2;

- Implementação da sugestão de Toshio Fukushima em "Reduction of round-off error in symplectic integrators" no método de Verlet. Futuramente cabe fazer tal análise e implementação nos outros métodos simpléticos.

---

## [2025-06-01] v0.4.2: Otimizações para simulações com massas iguais

Quando tomamos massas iguais (geralmente \(m=1/N\), mas nem sempre) muitos cálculos podem ser feitos mais diretamente, e às vezes até vetorialmente, então foram adicionadas funções alternativas que são chamadas quando as massas são todas iguais.

---

## [2025-05-31] v0.4.1: Tipos globais, versionamento e mais

- Foi criado um módulo "tipos" que contém os tipos principais utilizados e também define o tipo global REAL(pf)
  a partir da flag -DPRECISAO=X, onde X=32, 64 ou 128 (o padrão é 64);
- O json-fortran por padrão do MinGW vem compilado para REAL(64), então foi necessário adaptar o programa para
  lidar com qualquer tipo de entrada e saída com o json-fortran. A solução temporária foi interagir com o
  json-fortran somente através de REAL(64) e prévia ou posteriormente transformar os dados de ou para REAL(128).
  Isso pode limitar a precisão em simulações que exigem muito cuidado, mas por hora é suficiente.
- Versionamento agora aparece no "help".

---

## [2025-05-09] v0.4.0: Agora usamos JSON-Fortran!

Implementado o uso da biblioteca JSON-Fortran para a leitura e escrita de arquivos de condicionamento e de valores iniciais. Foi necessário atualizar toda a estrutura do programa, o que justifica a mudança de versão. Ainda falta permitir o uso de diferentes tipos de FLOAT.

---

## [2025-05-01] v0.3.2: Testes de relaxamento e anisotropia

Implementado o cálculo de anisotropia do tensor de inércia a partir de seus autovalores.

---

## [2025-04-08] v0.3.1: Melhorias no cálculo das colisões elásticas

Foi implementada uma melhoria significativa no cálculo das colisões elásticas, substituindo a necessidade do cálculo da base contendo o versor normal por um cálculo direto e mais eficiente. Para mais detalhes, ver a documentação técnica.

---

## [2025-03-16] v0.3.0: Octree e mais

Implementada a possibilidade de uso de árvores octanárias para verificação de colisões.

Embora teoricamente o método via octrees seja mais eficiente que a verificação direta,
são necessárias melhorias no código para que a eficiência possa ser observada. Mas funciona! Futuramente farei as melhorias devidas.

Também foi implementado o método descrito por Aarseth para geração de valores iniciais
sob condição de virial. Esta seção será reorganizada futuramente mas também funciona.

---

## [2025-03-02] v0.2.1: Correção na paralelização das forças

Neste dia comecei a fazer algum tipo de versionamento no programa, então vou contar a partir daqui.

A primeira atualização de 0.1 para 0.2.1 foi uma correção na paralelização ads forças, fazendo os \(N^2\) cálculos em vez de \(N(N-1)/2\) no caso paralelizado para garantir que não haja sobreescrição de dados.

---

## [2023-02-22]

- Commit inicial! Vamos lá.
