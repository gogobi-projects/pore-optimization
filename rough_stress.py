from rough import run
if __name__=='__main__':
    run([(80,2,k,[.18,.24],[.6,.625,.65]) for k in range(24)],'rough_stress.csv')
