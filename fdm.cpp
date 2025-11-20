#include <bits/stdc++.h>
#include <stdio.h>
#include <ctime>
#define r freopen("a8n0.5k.dat", "r", stdin)
#define w freopen("a8n0.5k.dat", "w", stdout)
#define r2 freopen("a8c0.5k.dat", "r", stdin)
#define w2 freopen("a8c0.5k.dat", "w", stdout)
#define r3 freopen("h1.txt", "r", stdin)
#define w3 freopen("h1.txt", "w", stdout)
#define pi 3.14159265358979323846
using namespace std;

const double alpha=0.75;
const double dt=0.0002;
const double dx=1.0/10;
const double dy=1.0/10;
const int t_size=5001;
const int x_size=int(1/dx)+1;
const int y_size=int(1/dy)+1;
double g[t_size+1]; 
double e[t_size+1]; 

int iter=0;;

double u[t_size][x_size][y_size];

double analytic(double x, double y, double t){
    return 1000*(0.5*t*t+t)*y*sin(x);
}
    
double func(double x, double y, double t){
    return 1000*(((0.5*tgamma(3)/tgamma(2.5))*pow(t,1.5)+(tgamma(2)/tgamma(1.5))*pow(t,0.5))*y*sin(x)+(0.5*t*t+t)*y*sin(x));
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

void eval_er(){
    double sum1=0.0, error=0.0,error2, sum2=0.0;
    //printf("asfdsf");
    for(int j=0; j<x_size; j++){
            for(int k=0; k<y_size; k++){
                sum1+=powl((u[iter][j][k]-analytic(j*dx,k*dy,(iter)*dt)),2);
            }
    }
    for(int j=0; j<x_size; j++){
            for(int k=0; k<y_size; k++){
                sum2+=powl(analytic(j*dx,k*dy,(iter)*dt),2);
            }
    }
    error=powl((sum1/((x_size*y_size-1))),0.5);
    error2=powl((sum1/((x_size*y_size-1)*(x_size*y_size))),0.5);
    printf("%d error=%.12f\n", iter,error);
    printf("%d error2=%.12f\n", iter,error2);
}
void show(){
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);      

        //cout<<"\n";
    //r2;
    //w2;
    //int l=0;
    //double b=0.0;
    //double m=0.0;
    //for(int j=0; j<x_size; j++){
    //        for(int k=0; k<y_size; k++){
      //          b=abs(u[iter][j][k]-analytic(j*dx, k*dy,(iter)*dt));
        ///        printf("%lf\t %lf\t %.9f\t %.9f\t %.12f\n", j*dx, k*dy, u[iter][j][k], analytic(j*dx, k*dy,(iter)*dt), b);
             //   if(b>0.0){
           //         //e[l]=b;
               //     if(m<b){
                   //     m=b;
                 //   }
                    //l+=1;
                //}

            //}
    //}

    //printf("max=%.12f",m);
    r;
    w;

    for(int j=0; j<x_size; j++){
            for(int k=0; k<y_size; k++){
                printf("%lf\t %lf\t %lf\n", j*dx, k*dy, u[iter][j][k]);
            }
    }
        //cout<<"\n";
           
}
void solve(){
    double time_spent = 0.0;
    ///printf("%d\n", number_nodes);
// Как найти время работы фрагмента кода?
// заголовочный файл с прототипом функции clock()

//         ...
    unsigned int start =clock(); // начальное время
    for(int j=0; j<x_size; j++){
        for(int k=0; k<y_size; k++){
            u[0][j][k]=0;
        }
    }
    for(int i=0; i<t_size; i++){
        //printf("%d\n", iter);
        for(int j=1; j<x_size-1; j++){
            u[i][j][0]=0.0;
            u[i][j][y_size-1]=0.0;
        }
        for(int k=1; k<y_size-1; k++){
            u[i][0][k]=1.0;
            u[i][x_size-1][k]=0.0;
            //printf("val=%lf\t %lf\t %lf\n", u[i][x_size-1][k], (x_size-1)*dx, k*dy);
        }
    }


    //double coef=pow(dt, alpha), rat1=dx*dx, rat2=dy*dy;

    for(int i=0; i<t_size-1; i++){
        printf("%d\n", iter);
        iter=i+1;

        for(int j=1; j<x_size-1; j++){
            for(int k=1; k<y_size-1; k++){
                
                u[i+1][j][k]=(pow(dt, alpha))*(((u[i][j-1][k]-2*u[i][j][k]+u[i][j+1][k])/(dx*dx))+((u[i][j][k-1]-2*u[i][j][k]+u[i][j][k+1])/(dy*dy)));
                ///printf("%d\t %lf\n",k, u[i][j][k+1]);
                for(int s=1; s<i+2; s++){
                    u[i+1][j][k]-=u[i+1-s][j][k]*g[s];
                }
                //printf("val=%.12f\n", u[i][j][k] );
                //cerr << "Error while opening the file " <<endl;
                //show();
            }
        }

        //printf("\n");
        if(iter==t_size-1){
            eval_er();
            //show();
            unsigned int end = clock(); // конечное время
    //unsigned int search_time = end_time - start_time; // искомое время
            time_spent += (double)(end - start) / CLOCKS_PER_SEC;
 
            printf("The elapsed time is %f seconds", time_spent);
        }
        //eval_er();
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
    double test=(pow(dt,alpha)/(dx*dx))+(pow(dt,alpha)/(dy*dy));

    unsigned int start =clock(); // начальное время
    eval_coef();
    solve();
    
    unsigned int end = clock(); // конечное время
    //unsigned int search_time = end_time - start_time; // искомое время
    time_spent += (double)(end - start) / CLOCKS_PER_SEC;
    printf("\n");
    if (test<=(alpha/2)){
        printf("Test passed successfully!");
    }
    else{
        printf("Test is failed");
    }
    //printf("The elapsed time is %f seconds", time_spent);
    show();
    
}