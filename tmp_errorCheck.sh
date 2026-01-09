for i in *; 
do 
    cd $i; 
    for i in SingleMuon*; 
    do 
        cd $i; 
        echo $PWD;
        grep -r "exit-code";
        grep -r "Total sum of weight"; 
        cd -;
    done; 
    cd ..; 
done
