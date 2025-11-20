#include <bits/stdc++.h>
#include <stdio.h>
#include <fstream>
#include <string>
#include <sstream>
#include <vector>
#define r freopen("a2n0.5k.dat", "r", stdin)
#define w freopen("a2n0.5k.dat", "w", stdout)
#define r2 freopen("a2c0.5k.dat", "r", stdin)
#define w2 freopen("a2c0.5k.dat", "w", stdout)
#define r3 freopen("h3.txt", "r", stdin)
#define w3 freopen("h3.txt", "w", stdout)
#include <ctime>
#define pi 3.14159265358979323846
using namespace std;

const double alpha=0.5;
const double dt=0.0000000001;
const int t_size=10000;
const double eps=0.000001;
const int coeft=20001;


const int number_nodes=4015;
const int number_centers=7828;
const int number_faces=3*number_centers;
//double u[y_size][x_size];
double node_coord[number_nodes][3];
int centers_nodes[number_centers][4];
double center_coord[number_centers][3];
int face_nodes[number_faces][3];
int center_face[number_centers][4];
int face_centers[number_faces][3];
int bound_nodes[210][3];
double normal[number_faces][3];
double ucent_value[number_centers][4];
double newucent_value[number_centers][4];
double allucent_value[number_centers][coeft];

double unode_value[number_nodes][4]; 
double ucent3_value[number_centers][2];
double g[20000]; 


vector< vector<int> >node_centers;

int zero;
double zero1;
string tyui;
double analytic(double x, double y, double t){
    return 1000*(0.5*t*t+t)*y*sin(x);
}
void show(){
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);      
    r;
    w;
    printf("\n");
    for(int i = 0; i < number_nodes; i++){
        for(int j=1; j<4; j++){
                //cout << ")))" << endl;
                //cout<<i<<" j "<<j<<" "<<ucent_value[i][j]<<" ";
            printf("%lf\t", unode_value[i][j],"%lf\t");
        }
        //cout<<"\n";
        printf("\n");    
    }
    r2;
    w2;
    printf("\n");
    for(int i = 0; i < number_centers; i++){
        for(int j=1; j<4; j++){
                //cout << ")))" << endl;
                //cout<<i<<" j "<<j<<" "<<ucent_value[i][j]<<" ";
            printf("%lf\t", ucent_value[i][j],"%lf\t");
        }
        //cout<<"\n";
        printf("\n");    
    }
    r3;
    w3;
    double b=0.0;
    double m=0.0;
    for(int i=0; i<number_nodes; i++){
        printf("%lf\t %lf\t %.9f\t %.9f\t %lf\n", unode_value[i][1],unode_value[i][2], unode_value[i][3],analytic(unode_value[i][1],unode_value[i][2],t_size*dt),abs(analytic(unode_value[i][1],unode_value[i][2],t_size*dt)-unode_value[i][3])/analytic(unode_value[i][1],unode_value[i][2],t_size*dt));
        b=abs(analytic(unode_value[i][1],unode_value[i][2],t_size*dt)-unode_value[i][3])/analytic(unode_value[i][1],unode_value[i][2],t_size*dt);
        if(analytic(unode_value[i][1],unode_value[i][2],t_size*dt)!=0.0 || unode_value[i][3]!=0.0){
                    //e[l]=b
            if(m<b){
                m=b;
            }
                    //l+=1;
        }
        
    }
    printf("max=%.12f",m);
}

double func(double x, double y, double t){
    return 1000*(((0.5*tgamma(3)/tgamma(2.5))*pow(t,1.5)+(tgamma(2)/tgamma(1.5))*pow(t,0.5))*y*sin(x)+(0.5*t*t+t)*y*sin(x));
}

double initcond(double x, double y){
    return (0.0);
}

double bound(double x, double y, double t){
    return 0.0;
}

double bound2(double x, double y, double t){
    return analytic(x,y,t);
}


void eval_er(){
    double sum1=0.0, error=0.0,sum2=0.0,error2=0.0;
    for(int i=0; i<number_nodes; i++){
        sum1+=powl((unode_value[i][3]-analytic(unode_value[i][1],unode_value[i][2],t_size*dt)),2);
    }
    for(int i=0; i<number_nodes; i++){
        sum2+=powl((analytic(unode_value[i][1],unode_value[i][2],t_size*dt)),2);
    }

    error=powl((sum1/(number_nodes*(number_nodes-1))),0.5);
    error2=powl((sum1/((number_nodes-1))),0.5);
    printf("error1=%.18f\n",  error);
    printf("error3=%.18f\n",  error2);
}

void eval_er2(){
    double sum=0.0, error=0.0;
    for(int i=0; i<10; i++){
        sum+=powl((ucent_value[i][3]-analytic(ucent_value[i][1],ucent_value[i][2],t_size*dt)),2);
        printf("analytic=%.12lf\t ucent_value[i][3]=%.12lf\n",pow((ucent_value[i][3]-analytic(ucent_value[i][1],ucent_value[i][2],t_size*dt)),2), ucent_value[i][3]);
    }
    error=powl((sum/90),0.5);
    printf("sum=%.18lf\n", sum);
    printf("error2=%.18f",  error);
}

void read_write(){
    ifstream in("nodes.txt");
    for (int  i = 0; i < number_nodes; i++) {    
        in >> node_coord[i][0];
        in >> node_coord[i][1];
        in >> node_coord[i][2];
        in >> zero1;
   }   
   ifstream qw("centers.txt");
   for (int i=0; i<number_centers; i++){
        qw>>centers_nodes[i][0];
        qw >> zero;  
        qw >> tyui;
        qw>>centers_nodes[i][1];
        qw>>centers_nodes[i][2];
        qw>>centers_nodes[i][3];        
   } 
}

void eval_coef(){
    g[0]=1.0;
    g[1]=-alpha;
    //printf("%lf", g[1]);
    double gam;
    for(int j=2; j<t_size; j++){
        gam=g[j-1]*((j-alpha-1)/j);
        //printf("%lf\t %lf\n",g[j-1], gam);
        g[j]=gam;
        gam=0.0;
    }
}



int search_cent_index(int a,int b, int k){
    int x=k;
    for(int i=k+1; i<number_centers; i++){
        if(centers_nodes[i][1]==a && centers_nodes[i][2]==b || centers_nodes[i][1]==b && centers_nodes[i][2]==a 
        || centers_nodes[i][2]==a && centers_nodes[i][3]==b || centers_nodes[i][2]==b && centers_nodes[i][3]==a
        || centers_nodes[i][1]==a && centers_nodes[i][3]==b || centers_nodes[i][1]==b && centers_nodes[i][3]==a){
            return i;
        }

    }
    return x;
}

void search_cent_infaces(int a, int z){
    int k=1;
    for (int i=0; i<number_faces; i++){
        if(face_centers[i][1]==a || face_centers[i][2]==a){
            center_face[z][k]=face_centers[i][0];
            k+=1;
        }
    }
}

int search(int a, int b, int num,int k,int j,int z){
    int x=0;
    for(int i=0; i<num-1; i++){
        if(face_nodes[i][1]==a && face_nodes[i][2]==b || face_nodes[i][1]==b && face_nodes[i][2]==a){
            x=1;
            return 1;
        }
        else{
            x=2;
        }
    }
    return x;
}

void define_arrays(){
    //cout<<"1"<<"\n";
    //cout<<number_nodes;
    for (int i=0; i<number_centers; i++){   
        center_coord[i][0]=centers_nodes[i][0];
        center_coord[i][1]=(node_coord[centers_nodes[i][1]-1][1]+node_coord[centers_nodes[i][2]-1][1]+node_coord[centers_nodes[i][3]-1][1])/3;
        center_coord[i][2]=(node_coord[centers_nodes[i][1]-1][2]+node_coord[centers_nodes[i][2]-1][2]+node_coord[centers_nodes[i][3]-1][2])/3;
        //cout<<"qwer"<< center_coord[i][0]<<" x "<<center_coord[i][1]<<" y "<<center_coord[i][2]<<"\n";
    }
    for(int i=0; i<number_nodes; i++){
        //cout<<"qwer"<< node_coord[i][0]<<" x "<<node_coord[i][1]<<" y "<<node_coord[i][2]<<"\n";
    }
    //cout<<number_nodes;

    int num=1;
    int b=1;
    for (int i=0; i<number_centers; i++){
        for(int j=1; j<4; j++){

            if(j==3 && search(centers_nodes[i][j-2],centers_nodes[i][j], num,i,j,j-2)!=1){
        
                face_nodes[num-1][0]=num;
                face_nodes[num-1][1]=centers_nodes[i][j-2];
                face_nodes[num-1][2]=centers_nodes[i][j];   
                
                face_centers[num-1][0]=num;
                face_centers[num-1][1]=centers_nodes[i][0];
                face_centers[num-1][2]=centers_nodes[search_cent_index(centers_nodes[i][j],centers_nodes[i][j-2],i)][0];
                
                
                if(search_cent_index(centers_nodes[i][j],centers_nodes[i][j-2],i)==i){
                    bound_nodes[b-1][0]=num;
                    bound_nodes[b-1][1]=centers_nodes[i][j];
                    bound_nodes[b-1][2]=centers_nodes[i][j-2];
                    b+=1;
                }
                num+=1;          
                //cout<<num<<"\n"<<face_centers[num-2][0]<<" "<<face_centers[num-2][1]<<" "<<face_centers[num-2][2]<<"\n";
            }
            if (j!=3 && search(centers_nodes[i][j],centers_nodes[i][j+1], num, i,j,j+1)!=1 ){
                
                face_nodes[num-1][0]=num;
                face_nodes[num-1][1]=centers_nodes[i][j];
                face_nodes[num-1][2]=centers_nodes[i][j+1];
                
                face_centers[num-1][0]=num;
                face_centers[num-1][1]=centers_nodes[i][0];
                face_centers[num-1][2]=centers_nodes[search_cent_index(centers_nodes[i][j],centers_nodes[i][j+1],i)][0];
                if(search_cent_index(centers_nodes[i][j],centers_nodes[i][j+1],i)==i){
                    bound_nodes[b-1][0]=num;
                    bound_nodes[b-1][1]=centers_nodes[i][j];
                    bound_nodes[b-1][2]=centers_nodes[i][j+1];
                    b+=1;
                }
                num+=1;   
                //cout<<num<<"\n"<<face_centers[num-2][0]<<" "<<face_centers[num-2][1]<<" "<<face_centers[num-2][2]<<"\n";
                //cout<<num<<"\n"<<face_nodes[num-2][0]<<" "<<face_nodes[num-2][1]<<" "<<face_nodes[num-2][2]<<"\n";
            }
           
        }      
        
        ucent_value[i][0]=center_coord[i][0];
        ucent_value[i][1]=center_coord[i][1];
        ucent_value[i][2]=center_coord[i][2];
        
        //cout<<"qwer"<< center_coord[i][0]<<" x "<<center_coord[i][1]<<" y "<<center_coord[i][2]<<"\n";
    }
    for(int i=0; i<number_centers; i++){
        //cout<<"qwer"<< centers_nodes[i][0]<<" x "<<centers_nodes[i][1]<<" y "<<centers_nodes[i][2]<<"\n";
        center_face[i][0]=centers_nodes[i][0];
        search_cent_infaces(center_face[i][0],i);
    }

    int k=0;
    
    vector<int>v1;
    //cout<<number_centers<<" "<<number_nodes;
    for(int i=0; i<number_nodes; i++){
        unode_value[i][0]=node_coord[i][0];
        unode_value[i][1]=node_coord[i][1];
        unode_value[i][2]=node_coord[i][2];

        v1.push_back(node_coord[i][0]);
    //    cout<<"node_coord "<<i<<" "<<node_coord[i][0]<<"\n";
        for(int k=0; k<number_centers; k++){
            //cout<<"qwer"<< centers_nodes[i][0]<<" x "<<centers_nodes[i][1]<<" y "<<centers_nodes[i][2]<<"\n";
            if(node_coord[i][0]==centers_nodes[k][1] || node_coord[i][0]==centers_nodes[k][2] || node_coord[i][0]==centers_nodes[k][3] ){
                //cout<<"cnet_nodes "<<centers_nodes[k][0]<<"\n";
                v1.push_back(centers_nodes[k][0]);
                //v1.shrink_to_fit();
                //cout<<"sfdsgf"<<"\n";
                //printf("%d\n", k);
            }
            //cout<<number_centers<<" "<<number_nodes;
        }
        node_centers.push_back(v1);
        v1.clear();
    }
    
}



double distance_points(double x1,double y1, double x2, double y2){
    double dist=0.0;

    dist=sqrt(pow((x2-x1),2)+pow((y2-y1),2));
    //cout<<"\n"<<dist<<" "<<x1<<" "<<y1;
    return dist;
}

void defnormal(){
    int v1=0, v2=0;
    double tx=0.0, ty=0.0;
    for(int i=0; i<number_faces; i++){
        normal[i][0]=face_nodes[i][0];
        v1=face_nodes[i][1];
        v2=face_nodes[i][2];
        //cout<<"\n"<<node_coord[v2-1][1]<<" "<<node_coord[v2-1][2];
        tx=(node_coord[v2-1][1]-node_coord[v1-1][1])/(distance_points(node_coord[v2-1][1],node_coord[v2-1][2],node_coord[v1-1][1],node_coord[v1-1][2]));
        ty=(node_coord[v2-1][2]-node_coord[v1-1][2])/(distance_points(node_coord[v2-1][1],node_coord[v2-1][2],node_coord[v1-1][1],node_coord[v1-1][2]));
        
        normal[i][1]=ty;
        normal[i][2]=-tx;
        //cout<<"\n"<<tx;
    }
}

int checkbound_face(int a){
    for(int i=0; i<200; i++){
        if(a==bound_nodes[i][0]){
            //printf("%d\t %d\t %d\n", bound_nodes[i][0], bound_nodes[i][1],bound_nodes[i][2]);
            return 1;
        }
    }
    return 2;
}

int search_normalsigns(int cent, int face){
    int ifc=center_face[cent-1][1];
    int ic=face_centers[face-1][1];
    //printf("cent=%d\t fcent1=%d\t fcent2=%d\n",cent,face_centers[face-1][1], face_centers[face-1][2]);
    if(cent==ic){
        return 1;
    }
    else{
        return -1;
    }
}

double delta(int x,int y,int z){
    int ic1=x;
    int ic2=y;
    double vecl_x=0.0;
    double vecl_y=0.0;
    double delta=0.0;
    int i=center_face[x-1][z];
    //printf("face=%d\n", i+1);
    //printf("\n");
    //for(int i=0; i<number_faces; i++){
    //    if(face_centers[i][1]==ic1 && face_centers[i][2]==ic2 || face_centers[i][1]==ic2 && face_centers[i][2]==ic1){

    if(checkbound_face(i)==1){
            vecl_x=0.5*(node_coord[face_nodes[i-1][1]-1][1]+node_coord[face_nodes[i-1][2]-1][1])
                    -center_coord[x-1][1];
            vecl_y=0.5*(node_coord[face_nodes[i-1][1]-1][2]+node_coord[face_nodes[i-1][2]-1][2])
                    -center_coord[x-1][2];
            delta=abs(vecl_x*normal[face_centers[i-1][0]-1][1]+vecl_y*normal[face_centers[i-1][0]-1][2]);
            return delta;
    }
    else{
            vecl_x=center_coord[x-1][1]-center_coord[y-1][1];
            vecl_y=center_coord[x-1][2]-center_coord[y-1][2];
            delta=abs(vecl_x*normal[face_centers[i-1][0]-1][1]+vecl_y*normal[face_centers[i-1][0]-1][2]);
            return delta;   
    }
    
      //  }
    //}

}

double node_interpolation(int a){
    double un_val=0, d=0, sum=0, area=0.0;
    for (int j = 1; j < node_centers[a-1].size(); j++){
        area=(distance_points(ucent_value[node_centers[a-1][j]-1][1],ucent_value[node_centers[a-1][j]-1][2], 
                                                    node_coord[a-1][1], node_coord[a-1][2]));
        d+=1/area;
        sum+=ucent_value[node_centers[a-1][j]-1][3]/area;
                
    }
    un_val=sum/d;
    return un_val;
}
double node_val(int a, double t){
    
    if(node_coord[a-1][1]==0.0){
            return bound(0.0,node_coord[a-1][2],t);
        }

    if(node_coord[a-1][1]==1.0){
            return bound2(1.0,node_coord[a-1][2],t);
        }

    if(node_coord[a-1][2]==0.0){
            return bound(node_coord[a-1][1],0.0,t);
        }
    if(node_coord[a-1][2]==1.0){
            return bound2(node_coord[a-1][1],1.0,t);
        }
    return node_interpolation(a);
}

int ncent(int a, int x){

    if(face_centers[center_face[a-1][x]-1][1]!= center_face[a-1][0]){
        return face_centers[center_face[a-1][x]-1][1];
    }
    return face_centers[center_face[a-1][x]-1][2];
}
double volume(int a){
    int n1=centers_nodes[a-1][1], n2=centers_nodes[a-1][2], n3=centers_nodes[a-1][3];
    double vol=0.0, x1=node_coord[n1-1][1], x2=node_coord[n2-1][1], x3=node_coord[n3-1][1],y1=node_coord[n1-1][2], y2=node_coord[n2-1][2], y3=node_coord[n3-1][2];
    vol=abs((x1*(y2-y3)+x2*(y3-y1)+x3*(y1-y2))/2);
    //printf("x1=%lf\t y1=%lf\t vol=%lf\n", x1, y1,vol);
    return vol;

}

void defcellbound(){
    for(int i=0; i<number_centers; i++){
        allucent_value[i][0]=initcond(ucent_value[i][1],ucent_value[i][2]);
        ucent_value[i][3]=initcond(ucent_value[i][1],ucent_value[i][2]);    
        //printf("%lf\t %lf\t %lf\t %lf\n", ((ucent_value[i][3])), ucent_value[i][0], ucent_value[i][1], ucent_value[i][2]);
    }
}



void solve(){
    //printf("%d\n", 1);
    //ios_base::sync_with_stdio(false);
    //cin.tie(NULL);  
    double d[4], d_add=0.0, d_add2=1.0, s=0.0, area=0.0, temp = 0, temp2=0, sum = 0,t;
    int iface=0, iface_node1=0, iface_node2=0, iter = 1;
    defcellbound();
    //r3;
    //w3;
    //cout<<"asfd";
    do{
        printf("%d\t %.11f\n", iter, temp);
        temp= 0;
        t=iter*dt;
        for (int i=0; i<number_centers; i++){
            //ucent3_value[i][1]=g[0]*ucent_value[i][3];
            d[1]=(delta(ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],1)-1][0],1));
            d[2]=(delta(ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],2)-1][0],2));
            d[3]=(delta(ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],3)-1][0],3));
            //printf("%lf\t %lf\t %lf\t %lf\n",ucent_value[i][0],d[1],d[2],d[3]);
            //printf("%lf\t %lf\n",ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],1)-1][0]);
            //printf("%lf\t %lf\n",ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],2)-1][0]);
            //printf("%lf\t %lf\n",ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],3)-1][0]);
            //ucent2_value[i][1]=func(ucent_value[i][1],ucent_value[i][2]);
            ///ucent_value[i][3]=func(ucent_value[i][1],ucent_value[i][2]);
            for(int j=1; j<4; j++){
                //if(check_boundnode(node_coord[face_nodes[center_face[i][j]-1][1]-1][0])==1){
                iface=center_face[i][j]-1;
                iface_node1=face_nodes[iface][1]-1;
                iface_node2=face_nodes[iface][2]-1;
                area=distance_points(node_coord[iface_node1][1],node_coord[iface_node1][2]
                        ,node_coord[iface_node2][1],node_coord[iface_node2][2]);
                

                //if(checkbound_face(iface+1)==1){

                
                if(node_coord[iface_node1][1]==1.0 && node_coord[iface_node2][1]==1.0){
                    //printf("cell=%lf\t node1=%d\t node2=%d\n", ucent_value[i][0], iface_node1+1,iface_node2+1);
                    s+=(((bound2(1.0,0.5*(node_coord[iface_node1][2]+node_coord[iface_node2][2]),t)-ucent_value[i][3])/d[j])*area        
                        -((node_val(face_nodes[iface][2],t)-node_val(face_nodes[iface][1],t))
                                /(d[j]*area))
                            *((node_coord[iface_node2][1]-node_coord[iface_node1][1])*(ucent_value[ncent(ucent_value[i][0],j)-1][1]-ucent_value[i][1])
                                +(node_coord[iface_node2][2]-node_coord[iface_node1][2])*(ucent_value[ncent(ucent_value[i][0],j)-1][2]-ucent_value[i][2])));    
                //cout<<"1 "<<d[j]<<"\n";
                //k+=1;
                    //printf("%lf\t %lf\t %lf\t %d\t %lf\n", s, ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],2)-1][0],j,bound(0.5*(node_coord[iface_node1][1]+node_coord[iface_node2][1]),0.5));
                    continue;  
                }
                if(node_coord[iface_node1][2]==1.0 && node_coord[iface_node2][2]==1.0){
                    //printf("cell=%lf\t node1=%d\t node2=%d\n", ucent_value[i][0], iface_node1+1,iface_node2+1);
                    s+=(((bound2(0.5*(node_coord[iface_node1][1]+node_coord[iface_node2][1]),1.0,t)-ucent_value[i][3])/d[j])*area        
                        -((node_val(face_nodes[iface][2],t)-node_val(face_nodes[iface][1],t))
                                /(d[j]*area))
                            *((node_coord[iface_node2][1]-node_coord[iface_node1][1])*(ucent_value[ncent(ucent_value[i][0],j)-1][1]-ucent_value[i][1])
                                +(node_coord[iface_node2][2]-node_coord[iface_node1][2])*(ucent_value[ncent(ucent_value[i][0],j)-1][2]-ucent_value[i][2])));    
                //cout<<"1 "<<d[j]<<"\n";
                //k+=1;
                    //printf("%lf\t %lf\t %lf\t %d\t %lf\n", s, ucent_value[i][0],ucent_value[ncent(ucent_value[i][0],2)-1][0],j,bound(0.5*(node_coord[iface_node1][1]+node_coord[iface_node2][1]),0.5));
                    continue;  
                }
                if(node_coord[iface_node1][1]==0.0 && node_coord[iface_node2][1]==0.0){
                    s+=(((bound(0.0,0.5*(node_coord[iface_node1][2]+node_coord[iface_node2][2]),t)-ucent_value[i][3])/d[j])*area        
                        -((node_val(face_nodes[iface][2],t)-node_val(face_nodes[iface][1],t))
                                /(d[j]*area))
                            *((node_coord[iface_node2][1]-node_coord[iface_node1][1])*(ucent_value[ncent(ucent_value[i][0],j)-1][1]-ucent_value[i][1])
                                +(node_coord[iface_node2][2]-node_coord[iface_node1][2])*(ucent_value[ncent(ucent_value[i][0],j)-1][2]-ucent_value[i][2])));
                    continue;
                }
                if(node_coord[iface_node1][2]==0.0 && node_coord[iface_node2][2]==0.0){
                    s+=(((bound(0.5*(node_coord[iface_node1][1]+node_coord[iface_node2][1]),0.0,t)-ucent_value[i][3])/d[j])*area        
                        -((node_val(face_nodes[iface][2],t)-node_val(face_nodes[iface][1],t))
                                /(d[j]*area))
                            *((node_coord[iface_node2][1]-node_coord[iface_node1][1])*(ucent_value[ncent(ucent_value[i][0],j)-1][1]-ucent_value[i][1])
                                +(node_coord[iface_node2][2]-node_coord[iface_node1][2])*(ucent_value[ncent(ucent_value[i][0],j)-1][2]-ucent_value[i][2])));
                    continue;
                }
                //}

                //k+=1;
                //d_add+=(area/d[j])*((pow(dt,alpha))/(volume(ucent_value[i][0])));
                //d_mult*=d[j];
                s+=(((ucent_value[ncent(ucent_value[i][0],j)-1][3]-ucent_value[i][3])/d[j])
                -((node_val(face_nodes[iface][2],t)-node_val(face_nodes[iface][1],t))
                    /(d[j]*area))
                        *((node_coord[iface_node2][1]-node_coord[iface_node1][1])*(ucent_value[ncent(ucent_value[i][0],j)-1][1]-ucent_value[i][1])
                            +(node_coord[iface_node2][2]-node_coord[iface_node1][2])*(ucent_value[ncent(ucent_value[i][0],j)-1][2]-ucent_value[i][2]))/area)*area;
              //  printf("s=%lf\t ucent=%lf\t j=%d\t %lf\t %lf\t %lf\t %lf\t %lf\n", s, ucent_value[i][0],j,ucent_value[ncent(ucent_value[i][0],j)-1][3],ucent_value[ncent(ucent_value[i][0],j)-1][0],ucent_value[i][3],node_val(face_nodes[iface][1]),node_val(face_nodes[iface][2]));
                //cout<<"5  "<<s<<"\n";
            }
            temp2=ucent_value[i][3];
            //printf("%lf\n", temp);
            //printf("%d\n", i );
            //printf("ucent=%d\t s=%lf\t vol=%lf\n", i+1, s, (volume(ucent_value[i][0])));
            ucent_value[i][3]=(((pow(dt,alpha))*(s+func(ucent_value[i][1],ucent_value[i][2],t)*(volume(ucent_value[i][0]))))/(volume(ucent_value[i][0])));
            //printf("%lf\n", ucent_value[i][3]);
            for(int k=max(0,iter-coeft); k<iter; k++){
                ucent_value[i][3]-=g[iter-k]*allucent_value[i][k];
            }
            //if((iter%coeft)==0){
            //    for(int k=1; k<iter; k++){
            //        ucent_value[i][3]-=g[k]*allucent_value[i][(iter%coeft)-k];
            //    }
            //}
            if(iter>coeft){
                sum+=allucent_value[i][(iter%coeft)-1];
                ucent_value[i][3]-=g[coeft]*sum;
                for(int k=0;k<coeft-1; k++ ){
                    //allucent_value[i][k-coeft]
                    allucent_value[i][k]=allucent_value[i][k+1];
                }
                 allucent_value[i][coeft-1]=ucent_value[i][3];
                    
            }

            else{
                allucent_value[i][(iter%coeft)]=ucent_value[i][3];
            }
            
            
            
            if(temp<abs(ucent_value[i][3]-temp2)){
                temp=abs(ucent_value[i][3]-temp2);
            }
            //printf("ucentvalue= %lf\n", ucent_value[i][3]);
            //printf("\n");
            //ucent3_value[i][1]+=g[iter]*ucent_value[i][3];
            //for(int k=1; k<iter+1; k++){
            //    trt+=pow(g[k],-k+iter+1)
            //}
            //for(int k=0; k<iter+1; k++){
            //    ucent3_value[i][1]+=g[k]*ucent_value[i][3]+g[k];
            //}

            s=0.0;
            d_add=0.0;
        }
        iter+=1;
    }while(iter<(t_size+1));
    for(int i=0; i<number_nodes; i++){
        unode_value[i][3]=node_interpolation(unode_value[i][0]);
    }
}

int main(){
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);  
    double time_spent = 0.0;
    ///printf("%d\n", number_nodes);
// Как найти время работы фрагмента кода?
// заголовочный файл с прототипом функции clock()

//         ...
    unsigned int start =clock(); // начальное время
    read_write();

    //for(int i=0; i<number_nodes; i++){
    //    cout<<"qwer"<< node_coord[i][0]<<" x "<<node_coord[i][1]<<" y "<<node_coord[i][2]<<"\n";
    //}
    eval_coef();
    define_arrays();
    //for(int i=0; i<210; i++){
    //    cout<<bound_nodes[i][0]<<" "<<bound_nodes[i][1]<<" "<<bound_nodes[i][2]<<"\n";
    //}
    //for(int i=0; i<node_centers.size(); i++){
      //  for(int j=0; j<node_centers[i].size(); j++){
        //    cout<<node_centers[i][j]<<" ";
        //}
        //cout<<"\n";
    //}

    //sgnormal();
    defnormal();
    //printf("asf=%.9f", 1.0/7.0);
    //defcellbound();
 
    solve();
    eval_er();
    unsigned int end = clock(); // конечное время
    //unsigned int search_time = end_time - start_time; // искомое время
    time_spent += (double)(end - start) / CLOCKS_PER_SEC;
 
    printf("The elapsed time is %f seconds", time_spent);
    //printf("time=%lf",search_time);
    eval_er2();
    show();

}