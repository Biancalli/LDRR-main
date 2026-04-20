import algorithm

def unpickle(file):
    import pickle
    with open(file, 'rb') as fo:
        dict = pickle.load(fo, encoding='bytes')
    return dict

data_batch_1 = unpickle("/Users/zhushangkai/Desktop/Xin/cifar-10-batches-py/data_batch_1")
algorithm.run_result(data_batch_1[b'data'].shape[0], 10, data_batch_1[b'data'].shape[1], None, None, None, data_batch_1[b'data'], data_batch_1[b'labels'])

