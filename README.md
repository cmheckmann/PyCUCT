# Python Codon Usage Comparison Tool (PyCUCT)
#### Video Demo: https://youtu.be/2l9AWbrcytU
#### Description: Compares codon usage given a codon usage table as command line argument for some organism(s) against three common expression organisms.

## Files included
```
codon_usage_table.txt
dna_translation_table.txt
input_example.txt
project.py
README.md
requirements.txt
test_project.py
```
## Folders included
```
.\
.\testfiles
```
## File descriptions
### codon_usage_table.txt
Contains codon usage tables obtained from https://www.kazusa.or.jp for three common expression organisms: *E. coli*, *S. cerevisiae*, and *P. pastorius*.
### dna_translation_table.txt
Contains a DNA translation table for standard genetic code, obtained from https://www.bioinformatics.org/JaMBW/2/3/TranslationTables.html.
### input_example.txt
Example file of user input, containing codon usage tables for one or more organisms. 
- Lines containing a comment start with `#` 
- Lines containing a title start with `>` 
- Blank lines are ignored  
- Any other lines are treated as a codon usage table pertaining to the last > Title 
- Titles are opional except when multiple organisms are provided. (Default title: `Unknown`). 
- Duplicate organisms/codon will be overwritten in the program 
### project.py
PyCUCT prorgam file, run as
> \> python project.py \<inputfile\>  
  
For help:
> \> python project.py -h
### README.md
This file :)
### requirements.txt
reuqirement to be installed with
> \> pip install \<name\>
### test_project.py
To test the program with 
> \> pytest
### .\testfiles
Contains files for testing the program, used by test_project.py.
## Scientific explanation
Most amino acids are being encoded by several codons, with some codons being used more frequently than others. It is commonly assumed that the codon frequency in a genome is proportional to the concentration of tRNAs encoding that codon. This means that translation often stalls at rare codons, while "waiting" for one of those rare tRNAs, which can be used to strategically slow down translation and allow proper protein folding.  
  
When recombinantly producing a protein from one organsims in another organism, codon usage can vary between the two organisms. Thus, regions where the native organism may slow down translation to allow for a critical folding step to occur may proceed at full speed in the expression host. On the other hand, regions that are translated rapidly in the native organism may be extremely slow in the expression organsim.  
  
Thus, there are different schools of thought. One may optimize the codon usage of the gene of interest to only use common codons of the expression host. This is called codon optimization, and is commonly an option when ordering synthesised genes provided by most companies. This can be quite succesful, and in many cases can lead to much higher protein titers as translation proceeds more rapidly. However, in some cases this can also result in higher rates of misfolded, inactive protein due to the protein as not enough time is provided for the protein to fold during translation. \
Thus, some people prefer to always use wild-type genes to try to maintain the translation speed in the native organism, and thus facilitate proper folding. This is indeed successful in some cases, but often still provides misfolded protein and lower protein titers due to a mismatch in what constituted a "rare codon" in the native organism vs the expression host. \
A third, albeit less common option, is to try to change codons so codon frequencies of the alterened gene in the expression organism match the codon frequencies of the wild-type gene in the native organism, this is referred to as codon harmoization. It should be noted that there are different opinions and metrics on how to do this in practice. e.g.  https://doi.org/10.1002/pro.3336,  https://doi.org/10.1002/pro.4223, https://doi.org/10.1002/1873-3468.13046, and https://doi.org/10.1186/s12934-023-02230-y.  
  
PyCUCT does not attempt to carry out codon harmonization, although it has been set up in a way that could allow adding this functionality in the future.  
  
Instead, PyCUCT takes as input codon usage tables, in the format found at https://www.kazusa.or.jp with frequencies in per 1000, and plots the difference in amino acid frequency, and codon usage for each amino acid, in comparison to three common expression organisms, *E. coli*, *S. cerevisiae*, and *P. pastorius*. This gives the user a visual indication of how different or similar codon usage patterns are between the organism(s) of interest and the expression organisms. This can help the user to make an informed decision when deciding between codon optimization, harmonization, or using the wild-type gene.

To visualize differences in usage/frequency, the concept of "excess" was used, whereby the difference in frequency between the organism of interest and the expression organism is devided by the sum of both frequencies. This has advantages over a simple difference expressed in %age points, which would exaggerate differences for common codons, as well as a ratio of usage, which would compress lower usage to the 0-1 range and expand higher usage to the 1-infinity range. Excess, a concept borrowed from chemistry, instead is constrained to the -100% to +100% range, where -100% implies that a codon (or amino acid) is inifinitely less common in the organism of intereset compared to the expression organism (i.e. the usage is 0). On the other hand, -100% implies that it's usage is infinitely more common compared to the expressino organism (i.e. the usage in the expression organism is 0). Equal usage corresponds to 0% excess.

## Explanation of program flow
- Hardcoded input files, as well as a grouping of amion acids by chemical properties, are included as global variables at the top of the file, as is a default truncation of `10` for the output file. 
- The `main()` function executes the program. It firsts handles the command line arguments (either the file of user input, or -h for help), then it proceeds to load the hard-coded files 
- and the user input into the program using `load_codon_frequency()`, `load_dna_translation()` and `reverse_translation()` (in form of nested dictionaries).  
- The program will stop if any errors are encounters at this stage and informs the user.   \
- The program then uses the codon frequency and codons\<-\>amino acid relationship to calculate amino acid frequencies (i.e. how common is a given amino acid) for each organism with `aa_frequency()`.   
- It then uses the amino acid frequency to calculate the relative frequency of each codon for each amino acid using `relative_codon_frequency()`.   
- Differences in these frequencies between each user provided organism and each expression organism are calculated in the form of %excess by `calc_excess()`.   
- `aa_frequency()`, `relative_codon_frequency()`, and `calc_excess()` expect data produced by the other functions, and may not throw errors if provided incorrect data.  
- Finally, the amino acid excess and codon excess data for each organism pair are passed to `make_figure()`, which uses `matplotlib` to generate a figure, which is then saved  
- to a file called `"<title of user organism> vs <title of expression organism>.csv"`, where the titles are truncated to `10` characters each. 





