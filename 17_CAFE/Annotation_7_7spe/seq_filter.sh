mkdir OG0000009/pep
ls OG0000009 | grep '.txt' | cut -d '.' -f1 | while read file
do
    seqkit grep -f OG0000009/${file}.txt \
    /path/to/project/genome_adj/15_OrthoFinder/pep5/primary_transcripts/${file}.pep > OG0000009/pep/${file}.fa
done

mkdir OG0000009/pep/tree
cat OG0000009/pep/*.fa > OG0000009/pep/tree/OG0000009.pep




mkdir OG0000020/pep
ls OG0000020 | grep '.txt' | cut -d '.' -f1 | while read file
do
    seqkit grep -f OG0000020/${file}.txt \
    /path/to/project/genome_adj/15_OrthoFinder/pep5/primary_transcripts/${file}.pep > OG0000020/pep/${file}.fa
done


