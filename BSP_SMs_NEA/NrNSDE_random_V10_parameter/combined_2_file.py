#!/usr/bin/env python
import numpy as np
# -*- coding: utf-8 -*-
import os
print ("hello");
file_name = "NrNSDE_Axis_10_Rinner_-10.000000_Rinter_-1.000000_NP_300_m_5.txt";
Axis = [5, 10, 15, 20, 25];
Rinner = [-6, -10, -16];
Rinter = [-1, -2, -3];
NP = [100, 200, 300, 400, 500, 600];
neighbor = [5];

Axis = [25, 50, 100, 200, 300, 500, 1000, 2000];
neighbor = [5];
Rinner = [-16];
Rinter = [-2];
NP = [600];


Axis = [50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 1000, 1050, 1100, 2000];
neighbor = [5];
Rinner = [-16];
Rinter = [-2];
NP = [600];

counts_succ = 0;
fd = open("combined.txt", 'w');
sep = ' ';
for ax in Axis:
    for rin in Rinner:
        for rint in  Rinter:
            for np in NP:
                for m in neighbor:
                    file_name = "./Results/NrNSDE_random_Axis_%d_Rinner_%.6f_Rinter_%.6f_NP_%d_m_%d.txt" %(ax, rin, rint, np, m);

                    array_list = [];
                    array_list.append(str(ax));
                    array_list.append(str(rin));
                    array_list.append(str(rint));
                    array_list.append(str(np));
                    array_list.append(str(m));
                    
                    if os.path.exists(file_name) == False:
                        fd.write(sep.join(array_list))
                        fd.write('\n');
                        print("faied", file_name);
                        continue;
                    
                    
                    data = open(file_name);

                    flag = 0;

                    for  line in  data.readlines():
                        
                        num = line.split();
                        # print(len(num));
                        # print(num);
                        if num == []:
                            if flag == 1:
                                continue
                            #array_list.append('bk', 'bk', 'bk', 'bk');
                            for tmp in range(1,8):
                                array_list.append('bk');
                            continue;
                        else:
                            if num[0] == '1th:':
                                flag = 1;
                                array_list.append('bk');
                            array_list.append(str(num[0]));

                    data.close();
                    counts_succ = counts_succ + 1;
                    print(file_name);
                    
                    #fd.write(str(array_list));
                    fd.write(sep.join(array_list));
                    fd.write('\n');
print(counts_succ);                    
fd.close();


