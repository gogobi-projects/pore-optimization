from rough import run
if __name__=='__main__':
    run([(80,2,k,[0,.04,.08,.12,.18],[.65]) for k in range(24)],'rough_fine.csv')
    run([(80,2,k,[.08,.12],[.60,.625]) for k in range(24)],'rough_margin.csv')
