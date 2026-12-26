"""Generate the auxiliary horizon table by reachable states."""
import csv
from daily import ROOT,early_days

if __name__=='__main__':
    with (ROOT/'results/negative_days.csv').open('x',newline='') as file:
        out=csv.DictWriter(file,fieldnames=['model','h','upper'],lineterminator='\n')
        out.writeheader()
        out.writerows(early_days())
